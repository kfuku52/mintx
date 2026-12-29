//! Bind an ordered long library to the standalone engines and audit every
//! pass at the common insert boundary, before any consensus-only processing.
use super::{
    reads::{base_counts, extension, valid_phred, LongLibrary, ShortLibrary},
    Args, SampleDigest, Taxonomy,
};
use anyhow::{ensure, Context, Result};
use mintx_io::{
    open_text,
    reads::{with_long_runs, Counts},
    Record,
};
use mintx_v3::{
    long::{self, quant, ConsensusOptions, LongReads},
    representatives::OrfStarts,
};
use serde::Serialize;
use serde_json::{json, Value};
use std::{cell::RefCell, io::BufRead, path::Path, rc::Rc};

#[derive(Default, PartialEq, Serialize)]
struct Report {
    run: String,
    source: &'static str,
    reads: u64,
    bases: u64,
    min_length: usize,
    max_length: usize,
    acgtn: [u64; 5],
    reads_with_ambiguity: u64,
    excluded_alignments: u64,
    replay_sha256: String,
}

impl Report {
    fn observe(&mut self, r: &Record, format: &'static str) -> Result<()> {
        let n = r.seq.len();
        ensure!(n > 0, "empty sequence in long-read input");
        let source = if format == "fastx" {
            ensure!(!r.id.is_empty(), "missing long insert ID");
            if let Some(q) = &r.qual {
                ensure!(
                    q.len() == n && valid_phred(q),
                    "invalid long FASTQ qualities"
                );
                "fastq"
            } else {
                "fasta"
            }
        } else {
            format
        };
        ensure!(
            self.reads == 0 || self.source == source,
            "mixed FASTA and FASTQ in one run"
        );
        self.source = source;
        self.min_length = if self.reads == 0 {
            n
        } else {
            self.min_length.min(n)
        };
        self.max_length = self.max_length.max(n);
        self.reads += 1;
        self.bases += n as u64;
        let counts = base_counts(&r.seq);
        if counts[4] != 0 {
            ensure!(
                r.seq.iter().all(|b| b"ACGTNRYSWKMBDHV".contains(b)),
                "invalid nucleotide in long insert {}",
                self.reads
            );
            self.reads_with_ambiguity += 1;
        }
        for (sum, count) in self.acgtn.iter_mut().zip(counts) {
            *sum += count;
        }
        Ok(())
    }
}

#[derive(Default)]
struct Replay {
    current: Report,
    digest: SampleDigest,
    reports: Vec<Report>,
    passes: usize,
    next: usize,
}

impl Replay {
    fn observe(
        &mut self,
        i: usize,
        record: Option<&Record>,
        counts: &Counts,
        runs: &[(String, &'static str)],
    ) -> Result<()> {
        ensure!(i == self.next, "incomplete long-read pass");
        let (id, format) = &runs[i];
        if let Some(r) = record {
            self.current.observe(r, format)?;
            self.digest.sequence(&r.seq);
            return Ok(());
        }
        let mut report = std::mem::take(&mut self.current);
        ensure!(
            report.reads > 0 && report.reads == counts.singles,
            "no biological inserts in run {id}"
        );
        report.run = id.clone();
        report.excluded_alignments = counts.excluded;
        report.replay_sha256 = std::mem::take(&mut self.digest).finish();
        if self.passes == 0 {
            self.reports.push(report);
        } else {
            ensure!(
                self.reports[i] == report,
                "long-read replay changed in run {id}"
            );
        }
        self.next += 1;
        if self.next == runs.len() {
            self.next = 0;
            self.passes += 1;
        }
        Ok(())
    }
}

pub struct Plan<'a> {
    library: &'a LongLibrary,
    input: LongReads,
    consensus: Option<ConsensusOptions>,
}

impl<'a> Plan<'a> {
    pub fn new(library: &'a LongLibrary, hybrid: bool) -> Result<Self> {
        let input = LongReads {
            path: library.runs[0].path.clone(),
            platform: library.platform.parse().map_err(anyhow::Error::msg)?,
            evidence: None,
            map_only: false,
            resolved: None,
            combined: None,
        };
        let consensus = (!hybrid).then(|| ConsensusOptions::for_input(&input));
        Ok(Self {
            library,
            input,
            consensus,
        })
    }

    pub fn policy(&self) -> Value {
        let platform = self.input.platform;
        let mut policy = json!({
            "platform":platform.name(), "input":"basecalled_adapter_trimmed_inserts",
            "quantification":{"engine":"long-quant","seed_k":platform.consensus_k(),"trim_polya":false},
        });
        policy["assembly"] = if let Some(options) = self.consensus {
            json!({"engine":"long-consensus","seed_k":platform.consensus_k(),
                "sort":options.sort,"overlap":options.ends.overlap,
                "trim_polya":options.ends.trim_polya,"polish":options.polish})
        } else {
            json!({"engine":"graph_projection","seed_k":platform.k(),"map_only":self.input.map_only,
                "trim_polya":false,"sort":false,"overlap":false,"polish":false})
        };
        policy
    }

    fn consume<T>(&self, run: impl FnOnce() -> Result<T>) -> Result<(T, Replay)> {
        let replay = Rc::new(RefCell::new(Replay::default()));
        let progress = replay.clone();
        let paths = self.library.runs.iter().map(|r| r.path.clone()).collect();
        let runs: Vec<_> = self
            .library
            .runs
            .iter()
            .map(|r| {
                let format = if extension(&r.path, "bam") {
                    "bam"
                } else if extension(&r.path, "sra") {
                    "sra"
                } else if extension(&r.path, "sralite") {
                    "sra_lite"
                } else {
                    "fastx"
                };
                (r.id.clone(), format)
            })
            .collect();
        let result = with_long_runs(
            paths,
            move |i, r, counts| progress.borrow_mut().observe(i, r, counts, &runs),
            run,
        )?;
        let replay = Rc::into_inner(replay)
            .context("long reader still open")?
            .into_inner();
        ensure!(
            replay.passes > 0 && replay.next == 0 && replay.current.reads == 0,
            "incomplete long-read replay"
        );
        Ok((result, replay))
    }

    pub fn assemble(
        &mut self,
        args: &Args,
        short: Option<&ShortLibrary>,
        tax: &Taxonomy,
        dir: &Path,
    ) -> Result<Value> {
        let path = |name| dir.join(args.filename(name));
        self.input.evidence = Some(path("long-evidence.tsv"));
        let (mut result, replay) = self.consume(|| {
            if let Some(short) = short {
                return super::assemble_graph(args, short, tax, dir, Some(&self.input));
            }
            let stats = long::assemble_with_options(
                &self.input,
                &path("full.fa"),
                Some(&path("report.tsv")),
                args.min_len,
                args.threads.get(),
                args.memory(),
                self.consensus.context("missing consensus policy")?,
            )?;
            ensure!(
                stats.output_records > 0,
                "no consensus transcripts, check insert support and --min-len"
            );
            let report = super::assembly_report(&path("report.tsv"))?;
            Ok(json!({"report":report,"selection":"long-quant"}))
        })?;
        let report = &result["report"];
        // Every successful polished catalog has a first round. Only a
        // changed draft can require a second. Each must replay all runs.
        let options = self.consensus.unwrap_or_default();
        ensure!(
            if options.polish {
                (2..=3).contains(&replay.passes)
            } else {
                replay.passes == 1
            },
            "unexpected number of long assembly passes"
        );
        let total = |count: fn(&Report) -> u64| replay.reports.iter().map(count).sum::<u64>();
        ensure!(
            report["long_records"] == total(|r| r.reads)
                && report["long_bases"] == total(|r| r.bases)
                && report["long_excluded_alignments"].as_u64().unwrap_or(0)
                    == total(|r| r.excluded_alignments)
                && report["long_platform"] == self.input.platform.name()
                && report["long_seed_k"] == self.policy()["assembly"]["seed_k"]
                && report.get("long_polished_records").is_some() == options.polish
                && report.get("long_trimmed_bases").is_some() == options.ends.trim_polya,
            "long assembly inputs disagree with run QC or policy"
        );
        result["long_runs"] = json!(replay.reports);
        result["long_passes"] = json!(replay.passes);
        Ok(result)
    }

    pub fn quantify(
        &self,
        args: &Args,
        tax: &Taxonomy,
        starts: OrfStarts,
        assembly: &Value,
        dir: &Path,
    ) -> Result<Value> {
        let path = |name| dir.join(args.filename(name));
        let tx = path("transcripts.tsv");
        let groups = path("groups.tsv");
        let reps = path("representatives.fa");
        let map = path("map.tsv");
        let (stats, replay) = self.consume(|| {
            quant::quantify(
                &args.artifact("assembly", "full.fa"),
                &self.input.path,
                &tx,
                quant::Options {
                    platform: self.input.platform,
                    threads: args.threads.get(),
                    memory: args.memory(),
                    supported: None,
                    retained: None,
                    coding_rescue: None,
                    code: tax.code,
                    starts,
                    representatives: self.consensus.map(|_| quant::Representatives {
                        fasta: &reps,
                        map: Some(&map),
                        quant: Some(&groups),
                    }),
                },
            )
        })?;
        ensure!(
            replay.passes == 1
                && json!(replay.reports) == assembly["long_runs"]
                && assembly["report"]["long_records"] == stats.reads,
            "long-read replay differs from assembly"
        );
        ensure!(
            stats.ambiguous <= stats.assigned && stats.assigned <= stats.reads,
            "invalid long-read assignments"
        );
        let t = totals(&tx, false, stats.assigned)?;
        ensure!(
            assembly["report"]["output_records"] == t.rows
                && t.unique == (stats.assigned - stats.ambiguous) as u64,
            "long quantification catalog or unique count mismatch"
        );
        let mut result = json!({
            "unit":"reads","normalization":"CPM","reads":stats.reads,"assigned":stats.assigned,
            "unassigned":stats.reads-stats.assigned,"unique":t.unique,"ambiguous":stats.ambiguous,
            "assignment_fraction":stats.assigned as f64/stats.reads as f64,
            "supported":stats.supported,"transcripts":t.rows,"zero_cpm":t.zero,
        });
        if let Some(n) = stats.representatives {
            let g = totals(&groups, true, stats.assigned)?;
            ensure!(
                g.rows == n as u64 && g.members == t.rows,
                "long group membership mismatch"
            );
            result["groups"] = json!(g.rows);
            result["zero_group_cpm"] = json!(g.zero);
        }
        Ok(result)
    }
}

#[derive(Default)]
struct Totals {
    rows: u64,
    zero: u64,
    unique: u64,
    members: u64,
}

fn totals(path: &Path, group: bool, assigned: usize) -> Result<Totals> {
    let mut lines = open_text(path)?.lines();
    let header = if group {
        "Name\tMembers\tCPM\tNumReads"
    } else {
        "Name\tLength\tCPM\tNumReads\tUniqueReads\tAmbiguousReads\tOverhangReads"
    };
    ensure!(
        lines.next().transpose()?.as_deref() == Some(header),
        "invalid long quantification header"
    );
    let mut t = Totals::default();
    let (mut reads, mut cpm) = (0., 0.);
    for line in lines {
        let line = line?;
        let f: Vec<_> = line.split('\t').collect();
        ensure!(
            f.len() == if group { 4 } else { 7 },
            "invalid long quantification row"
        );
        let count = f[3].parse::<f64>()?;
        let rate = f[2].parse::<f64>()?;
        ensure!(
            rate.is_finite() && count.is_finite() && rate >= 0. && count >= 0.,
            "invalid long estimate"
        );
        if group {
            t.members += f[1].parse::<u64>()?;
        } else {
            t.unique += f[4].parse::<u64>()?;
        }
        t.rows += 1;
        t.zero += u64::from(rate == 0.);
        reads += count;
        cpm += rate;
    }
    // Each printed value loses at most half a unit in the sixth place.
    // Before printing, a fractional weight can pass through up to one
    // addition per assignment, then one per member in a group. Allow one
    // epsilon per operation including normalization and summing these rows.
    let rounding = t.rows as f64 * 0.5e-6;
    let relative = (assigned as f64 + t.members as f64 + t.rows as f64 + 4.) * f64::EPSILON;
    let matches =
        |sum: f64, expected: f64| (sum - expected).abs() <= rounding + relative * expected;
    let expected = if assigned == 0 { 0. } else { 1e6 };
    ensure!(
        matches(reads, assigned as f64) && matches(cpm, expected),
        "long quantification totals mismatch"
    );
    Ok(t)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_qc_counts_all_ambiguities_and_validates_the_whole_insert() -> Result<()> {
        let mut read = Record {
            id: "insert".into(),
            seq: b"ACGTNRYSWKMBDHV".repeat(257),
            qual: Some(vec![53; 15 * 257]),
        };
        let mut report = Report::default();
        report.observe(&read, "fastx")?;
        assert_eq!(report.acgtn, [257, 257, 257, 257, 11 * 257]);
        assert_eq!(report.reads_with_ambiguity, 1);
        *read.seq.last_mut().unwrap() = b'X';
        let err = report.observe(&read, "fastx").unwrap_err();
        assert!(err.to_string().contains("invalid nucleotide"));
        Ok(())
    }

    #[test]
    fn deep_three_way_ties_allow_roundoff_but_reject_changed_totals() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("counts.tsv");
        // The engine adds 1/3 to each target 700,000 times, then prints
        // the resulting count and the independently rounded CPM.
        for group in [false, true] {
            let (header, rest) = if group {
                ("Name\tMembers\tCPM\tNumReads", "")
            } else {
                (
                    "Name\tLength\tCPM\tNumReads\tUniqueReads\tAmbiguousReads\tOverhangReads",
                    "\t0\t700000\t0",
                )
            };
            let mut data = format!("{header}\n");
            for id in ["a", "b", "c"] {
                data.push_str(&format!("{id}\t1\t333333.333336\t233333.333336{rest}\n"));
            }
            std::fs::write(&path, &data)?;
            assert_eq!(totals(&path, group, 700_000)?.rows, 3);
            for (old, new) in [
                ("233333.333336", "233333.343336"),
                ("333333.333336", "333333.343336"),
            ] {
                std::fs::write(&path, data.replacen(old, new, 1))?;
                assert!(totals(&path, group, 700_000).is_err());
            }
        }
        Ok(())
    }
}
