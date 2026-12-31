//! Mapping input for the quantification pass. A corrected assembly already
//! has a compact copy of each fragment *before* substitution correction.
//! Replay that copy only after checking the original gzip inputs.
use super::*;
use mintx_io::reads::GzipFingerprint;

pub(super) const MAX_REPLAY: usize = 128 << 20;

// FASTX has a fixed layout. A longer adaptive assembly prefix still
// measures the same first pairs (or the same initial single-end tags).
// Skip expensive checks on large files except for limited passes.
// Replay::fits applies the actual retention cap after decoding.
pub(super) fn eligible(library: Library<'_>, limit: Option<ReadLimit>) -> bool {
    std::iter::once(library.left)
        .chain(library.right)
        .all(|path| {
            mintx_io::is_gzip(path)
                && (limit.is_some() || path.metadata().is_ok_and(|m| m.len() <= MAX_REPLAY as u64))
        })
}

pub(crate) enum QuantReplay {
    Raw(Box<Reads>),
    Merged(GzipFingerprint, Vec<Stored>, u64),
}

impl From<Reads> for QuantReplay {
    fn from(reads: Reads) -> Self {
        Self::Raw(Box::new(reads))
    }
}

pub(crate) enum Mapping {
    Read(Box<Input>),
    Merged(Vec<Stored>, u64, bool),
}

impl Mapping {
    pub fn open(
        library: Library<'_>,
        trim_quality: bool,
        limit: Option<ReadLimit>,
        replay: Option<QuantReplay>,
    ) -> Result<Self> {
        let replay = match replay {
            Some(QuantReplay::Raw(reads)) => Some(*reads),
            Some(QuantReplay::Merged(check, batches, fragments)) => {
                if check.unchanged(limit) {
                    let paired = library.right.is_some() || library.interleaved;
                    return Ok(Self::Merged(batches, fragments, paired));
                }
                None
            }
            None => None,
        };
        Ok(Self::Read(Box::new(Input::open(
            library,
            trim_quality,
            Pass { limit, replay },
            false,
        )?)))
    }

    /// Reuse assembly's mate checks, adapter clipping and overlap consensus.
    /// The second read, when present, is in fragment orientation. Keep
    /// original pairing separate from whether consensus left a second read.
    pub fn map_fragments<Worker: Default, Item: Send>(
        self,
        (threads, memory): (usize, MemoryLimit),
        keep_quality: bool,
        sample_organism: Option<crate::Organism>,
        checkpoint: impl Fn() -> Result<()> + Sync,
        map: impl Fn(&mut Worker, Read<'_>, Option<Read<'_>>, bool) -> Item + Sync,
        mut visit: impl FnMut(Item) + Send,
    ) -> Result<u64> {
        let consume = |items: Vec<Item>| {
            checkpoint()?;
            memory.check("read placement")?;
            for item in items {
                visit(item);
            }
            Ok(())
        };
        let mut input = match self {
            Self::Read(input) => *input,
            Self::Merged(batches, fragments, paired) => {
                debug_assert!(
                    !keep_quality && sample_organism.is_none() && memory.bytes().is_none()
                );
                let mut batches = batches.into_iter();
                pipeline(
                    Source::Mapping,
                    || Ok(batches.next()),
                    |batch, worker: &mut Worker| {
                        let mut items = Vec::with_capacity(batch.read_count());
                        batch.visit_fragments(|a, b| {
                            items.push(map(worker, a, b, paired));
                        });
                        items
                    },
                    consume,
                    threads,
                )?;
                return Ok(fragments);
            }
        };
        // Match the adaptive assembly prefix when replaying a sample stream.
        let (sample, _) = input.sample(sample_organism.is_some())?;
        let pairs = pair_policy(
            &sample,
            sample_organism.is_some(),
            sample_organism == Some(crate::Organism::Eukaryote),
        );
        let (threads, size) = memory.plan(threads)?;
        // Keep qualities even when the sample rules out overlap consensus.
        let handoff = (threads > 1 || memory.bytes().is_none())
            .then(|| keep_quality || pairs.mode() != overlap::Mode::Separate);
        pipeline(
            Source::Mapping,
            input.batches(sample, size, memory, handoff),
            |batch, state: &mut (Worker, Overlap)| {
                let (worker, overlap) = state;
                let mut items = Vec::with_capacity(batch.len());
                merge_fragments(batch, overlap, &pairs, |left, right, paired| {
                    items.push(map(worker, left, right, paired));
                });
                items
            },
            consume,
            threads,
        )?;
        Ok(input.reads.counts.pairs + input.reads.counts.singles)
    }
}

impl stored::Decoder {
    fn read<'a>(&'a mut self, data: &'a [u8], len: usize, packed: bool) -> Read<'a> {
        let seq = if packed {
            self.decode(data, len, true)
        } else {
            data
        };
        Read { seq, qual: None }
    }
}

impl Stored {
    fn visit_fragments(&self, mut observe: impl FnMut(Read<'_>, Option<Read<'_>>)) {
        // Keep the first mate encoded until its partner arrives. Each
        // packed mate is decoded only once and verbatim reads stay borrowed.
        let mut pending = None;
        let mut left = stored::Decoder::default();
        let mut last = stored::Decoder::default();
        self.encoded(|head, len, packed, end| {
            if !end {
                debug_assert!(pending.is_none());
                pending = Some((head, len, packed));
                return;
            }
            let read = last.read(head, len, packed);
            if let Some((bytes, n, encoded)) = pending.take() {
                observe(left.read(bytes, n, encoded), Some(read));
            } else {
                observe(read, None);
            }
        });
        debug_assert!(pending.is_none());
    }
}

#[cfg(all(test, not(feature = "short-study")))]
mod tests {
    use super::*;

    #[test]
    fn fragment_replay_keeps_mates_separate_across_length_and_encoding_changes() {
        let long = vec![b'C'; 16_385];
        let fragments: [(&[u8], Option<&[u8]>); 6] = [
            (&long, Some(b"TAGCA")),
            (b"GTN", Some(&long)),
            (b"A", None),
            (b"AGT", Some(b"TGNC")),
            (b"NC", Some(b"N")),
            (b"ACGTA", Some(b"T")),
        ];
        let mut batch = Stored::default();
        for (left, right) in fragments {
            batch.push(left, right.is_none());
            if let Some(right) = right {
                batch.push(right, true);
            }
        }
        let mut expected = fragments.into_iter();
        batch.visit_fragments(|left, right| {
            assert!(left.qual.is_none() && right.is_none_or(|r| r.qual.is_none()));
            assert_eq!((left.seq, right.map(|r| r.seq)), expected.next().unwrap());
        });
        assert!(expected.next().is_none());
    }

    #[test]
    fn integrated_replay_uses_uncorrected_consensus_and_falls_back_on_drift() -> Result<()> {
        use std::io::Write;
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("paired.fq.gz");
        let mut config = crate::Config::new(&path, dir.path().join("out.fa"));
        config.quant_out = Some(dir.path().join("q.tsv"));
        config.correction = Correction::On;
        config.trim_quality = true;
        let mut library = Library::new(&path, None);
        library.interleaved = true;
        let memory = MemoryLimit::default();
        let write = |n| {
            mintx_io::output::atomic(&path, |out| {
                for i in 0..n {
                    let mut seq = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGT".to_vec();
                    let mut mate = mintx_kmer::reverse_complement_sequence(&seq[14..]);
                    if i % 3 == 0 {
                        mate.fill(b'C');
                    }
                    seq.truncate(39);
                    if i == 3 {
                        seq[24] = b'A';
                    }
                    if i == 4 {
                        seq[10] = b'N';
                    }
                    for (id, bases) in [(1, &seq), (2, &mate)] {
                        writeln!(
                            out,
                            "@r{i}/{id}\n{}\n+\n{}!!!!",
                            std::str::from_utf8(bases)?,
                            "I".repeat(bases.len() - 4)
                        )?;
                    }
                }
                Ok(())
            })
        };
        write(1031)?;
        let load = |limit, reuse| load_from(&config, library, 3, memory, limit, vec![], reuse);
        let collect = |input: Mapping| -> Result<_> {
            let mut out = Vec::new();
            let count = input.map_fragments(
                (3, memory),
                false,
                None,
                || Ok(()),
                |_: &mut (), a, b, paired| (a.seq.to_vec(), b.map(|x| x.seq.to_vec()), paired),
                |item| out.push(item),
            )?;
            assert_eq!(out.len() as u64, count);
            Ok(out)
        };
        let (_, _, stats, replay) = load(None, true)?;
        assert!(stats.corrected_bases > 0);
        assert!(stats.merged > 0 && stats.merged < 1031);
        let fast = Mapping::open(library, true, None, replay)?;
        assert!(matches!(fast, Mapping::Merged(..)));
        let reference = collect(Mapping::open(library, true, None, None)?)?;
        assert_eq!(reference.len(), 1031);
        assert_eq!(collect(fast)?, reference);
        assert!(load(None, false)?.3.is_none());
        for limit in [ReadLimit::Reads(11), ReadLimit::Bases(401)] {
            let replay = load(Some(limit), true)?.3;
            let limited = Mapping::open(library, true, Some(limit), replay)?;
            assert!(matches!(limited, Mapping::Merged(..)));
            let original = Mapping::open(library, true, Some(limit), None)?;
            assert_eq!(collect(limited)?, collect(original)?);
        }
        let replay = load(None, true)?.3;
        write(19)?;
        let changed = Mapping::open(library, true, None, replay)?;
        assert!(matches!(changed, Mapping::Read(..)));
        assert_eq!(collect(changed)?.len(), 19);
        Ok(())
    }
}
