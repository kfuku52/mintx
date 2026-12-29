use std::{
    fs::File,
    io::Read,
    path::Path,
    process::{Child, ChildStdout, Command, Stdio},
};

use anyhow::{bail, ensure, Context, Result};
use noodles_bam as bam;
use noodles_sam::header::record::value::map::header::tag::{GROUP_ORDER, SORT_ORDER};
use tempfile::TempDir;

use super::{Counts, Fragment, Record};

struct Segment {
    record: Record,
    order: u8,
}

type Reader = bam::io::Reader<noodles_bgzf::io::Reader<Box<dyn Read>>>;

pub(super) struct Bam {
    input: Reader,
    record: bam::Record,
    collate: Option<Collate>,
    grouped: bool,
    pending: Option<Segment>,
}

impl Bam {
    pub fn open(path: &Path, scratch: Option<&Path>, long: bool) -> Result<Self> {
        let file = File::open(path).with_context(|| format!("open {}", path.display()))?;
        let mut input = Reader::new(Box::new(file));
        let header = input.read_header().context("read BAM header")?;
        let tags = header.header().map(|h| h.other_fields());
        let order = tags.and_then(|t| t.get(&SORT_ORDER));
        let mut grouped = order.is_some_and(|s| s == "queryname")
            || tags
                .and_then(|t| t.get(&GROUP_ORDER))
                .is_some_and(|s| s == "query");
        let mut collate = None;
        if !long && order.is_some_and(|s| s == "coordinate") {
            // Use bounded external collation rather than retaining all unmatched
            // mates in RAM. Avoid the lossy fast (-f) mode.
            let (proc, stdout) = Collate::start(path, scratch)?;
            input = Reader::new(Box::new(stdout));
            input
                .read_header()
                .context("read samtools collate header")?;
            collate = Some(proc);
            grouped = true;
        }
        Ok(Self {
            input,
            record: bam::Record::default(),
            collate,
            grouped,
            pending: None,
        })
    }

    fn read(&mut self, counts: &mut Counts) -> Result<Option<Segment>> {
        let r = &mut self.record;
        loop {
            if self.input.read_record(r).context("read BAM alignment")? == 0 {
                if let Some(proc) = &mut self.collate {
                    proc.finish()?;
                }
                return Ok(None);
            }
            let flags = r.flags();
            if !flags.is_secondary() && !flags.is_supplementary() {
                break;
            }
            counts.excluded += 1;
        }
        let flags = r.flags();
        let id = r
            .name()
            .map(|s| std::str::from_utf8(s.as_ref()))
            .transpose()?
            .unwrap_or("*")
            .to_owned();
        let order = if flags.is_segmented() {
            ensure!(
                id != "*" && flags.is_first_segment() != flags.is_last_segment(),
                "invalid paired BAM name or flags for {id}"
            );
            if flags.is_first_segment() {
                1
            } else {
                2
            }
        } else {
            0
        };
        let seq: Vec<u8> = r.sequence().iter().collect();
        ensure!(
            !seq.is_empty() && !seq.contains(&b'='),
            "BAM record {id} lacks an explicit sequence"
        );
        let scores = r.quality_scores();
        let qual = if scores.is_empty() || scores.iter().all(|v| v == 255) {
            None
        } else {
            ensure!(
                scores.len() == seq.len() && scores.iter().all(|v| v <= 93),
                "invalid BAM qualities for {id}"
            );
            Some(scores.iter().map(|q| q + 33).collect())
        };
        let mut record = Record { id, seq, qual };
        if flags.is_reverse_complemented() {
            record.reverse_complement_in_place();
        }
        Ok(Some(Segment { record, order }))
    }

    // Inspect the primary segment before grouping can convert an
    // orphaned mate into a singleton. Only sample libraries require
    // this stricter contract. Standalone readers still use next().
    pub(super) fn read_insert(&mut self, counts: &mut Counts, f: &mut Fragment) -> Result<bool> {
        let Some(segment) = self.read(counts)? else {
            return Ok(false);
        };
        ensure!(segment.order == 0, "paired reads in long BAM");
        f.left = segment.record;
        f.right = None;
        counts.singles += 1;
        Ok(true)
    }

    pub fn next(&mut self, counts: &mut Counts) -> Result<Option<Fragment>> {
        let first = match self.pending.take() {
            Some(s) => s,
            None => match self.read(counts)? {
                Some(s) => s,
                None => return Ok(None),
            },
        };
        let mut fragment = Fragment {
            left: first.record,
            right: None,
        };
        if first.order == 0 {
            return Ok(Some(fragment));
        }
        self.pending = self.read(counts)?;
        if self
            .pending
            .as_ref()
            .is_none_or(|s| s.record.id != fragment.left.id)
        {
            ensure!(
                self.grouped,
                "missing adjacent mate for {}. Group BAM by name with samtools collate",
                fragment.left.id
            );
            return Ok(Some(fragment));
        }
        let second = self.pending.take().unwrap();
        ensure!(
            second.order > 0 && first.order != second.order,
            "ambiguous mate flags for {}",
            fragment.left.id
        );
        let mut mate = second.record;
        if first.order > second.order {
            std::mem::swap(&mut fragment.left, &mut mate);
        }
        fragment.right = Some(mate);
        self.pending = self.read(counts)?;
        if self
            .pending
            .as_ref()
            .is_some_and(|s| s.record.id == fragment.left.id)
        {
            bail!(
                "more than two primary biological reads for {}",
                fragment.left.id
            );
        }
        Ok(Some(fragment))
    }
}

// A successful EOF is meaningful only if the producer also exited cleanly.
// Reap it on early parse errors and on memory-limit failures too.
struct Collate {
    child: Option<Child>,
    _dir: TempDir,
}

impl Collate {
    fn start(input: &Path, scratch: Option<&Path>) -> Result<(Self, ChildStdout)> {
        let path = input
            .canonicalize()
            .with_context(|| format!("open {}", input.display()))?;
        let dir = match scratch {
            Some(p) => tempfile::tempdir_in(p)?,
            None => tempfile::tempdir()?,
        };
        let mut child = Command::new("samtools")
            .args(["collate", "-u", "-O", "-T"])
            .arg(dir.path().join("collate"))
            .arg(path)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .spawn()
            .with_context(|| {
                format!(
                    "start samtools collate for {}. Check that samtools is on PATH",
                    input.display()
                )
            })?;
        let stdout = child.stdout.take().unwrap();
        Ok((
            Self {
                child: Some(child),
                _dir: dir,
            },
            stdout,
        ))
    }

    fn finish(&mut self) -> Result<()> {
        if let Some(mut child) = self.child.take() {
            let status = child.wait()?;
            ensure!(status.success(), "samtools collate failed ({status})");
        }
        Ok(())
    }
}

impl Drop for Collate {
    fn drop(&mut self) {
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::Reads;
    use noodles_sam::{self as sam, alignment::io::Write};
    use std::fs::File;

    fn fixture(order: &str, rows: &[(&str, u16, &str, &str)]) -> Reads {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sample.bam");
        let mut text = format!("@HD\tVN:1.6\tSO:{order}\n");
        for (id, flag, seq, qual) in rows {
            text.push_str(&format!(
                "{id}\t{flag}\t*\t0\t0\t*\t*\t0\t0\t{seq}\t{qual}\n"
            ));
        }
        let mut source = sam::io::Reader::new(text.as_bytes());
        let header = source.read_header().unwrap();
        let mut writer = noodles_bam::io::Writer::new(File::create(&path).unwrap());
        writer.write_header(&header).unwrap();
        for r in source.records() {
            writer.write_alignment_record(&header, &r.unwrap()).unwrap();
        }
        writer.try_finish().unwrap();
        Reads::short(&path, None, false, None).unwrap()
    }

    #[test]
    fn restores_segment_order_strand_and_qualities_and_counts_exclusions() {
        let mut reads = fixture(
            "queryname",
            &[
                ("a", 141, "AAAA", "*"),
                ("a", 256, "*", "*"),
                ("a", 2048, "GG", "##"),
                ("a", 93, "AACG", "!#35"),
                ("b", 77, "GGG", "III"),
                ("c", 4, "TTT", "III"),
            ],
        );
        let f = reads.next_fragment().unwrap().unwrap();
        assert_eq!(f.left.seq, b"CGTT");
        assert_eq!(f.left.qual.unwrap(), b"53#!");
        let mate = f.right.unwrap();
        assert_eq!(mate.seq, b"AAAA");
        assert_eq!(mate.qual, None);
        assert_eq!(reads.next_record().unwrap().unwrap().id, "b");
        assert_eq!(reads.next_record().unwrap().unwrap().id, "c");
        assert!(reads.next_record().unwrap().is_none());
        assert_eq!(
            (
                reads.counts.pairs,
                reads.counts.singles,
                reads.counts.excluded
            ),
            (1, 2, 2)
        );
    }

    #[test]
    fn rejects_ambiguous_pairing_and_absent_primary_sequences() {
        let left = ("a", 77, "ACGT", "IIII");
        for rows in [
            vec![left, left],
            vec![left, ("b", 141, "ACGT", "IIII")],
            vec![("a", 4, "*", "*")],
            vec![("a", 13, "ACGT", "IIII")],
        ] {
            assert!(fixture("unsorted", &rows).next_fragment().is_err());
        }
        let pair = [left, ("a", 141, "ACGT", "IIII")];
        assert!(fixture("queryname", &pair).next_record().is_err());
    }
}
