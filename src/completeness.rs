//! Shared native marker evaluation and reporting for assembly and saved catalogs.
#[path = "completeness_replay.rs"]
mod replay;
use crate::db;
use anyhow::{ensure, Context, Result};
use mintx_io::{output::Output, paths::validate_paths, Reader, Record};
use mintx_v3::{
    completeness::{check_memory, Assessment, Call, Evidence, Transcript},
    genetic_code::GeneticCode,
    representatives::Choice,
    MemoryLimit,
};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    io::Write,
    num::NonZeroUsize,
    path::{Path, PathBuf},
    time::Duration,
};

#[derive(clap::Args, Debug)]
#[command(
    after_help = "Native marker estimates, not official BUSCO results. Output paths ending in .gz are gzip-compressed."
)]
pub struct Args {
    /// Full transcript FASTA[.gz] with unique IDs.
    #[arg(short, long)]
    input: PathBuf,
    /// Optional FASTA[.gz] subset with identical IDs and sequences.
    #[arg(long)]
    representatives: Option<PathBuf>,
    /// Versioned BUSCO lineage name, local directory or tar.gz.
    #[arg(long)]
    lineage: String,
    /// NCBI translation table.
    #[arg(long, default_value = "1", value_name = "ID")]
    genetic_code: GeneticCode,
    /// Skip overlapping-codon realignment across interrupted reading frames.
    /// Keep six-frame ORF searches, retries and fragments, including for marker-aware selection.
    #[arg(long)]
    no_codon_rescue: bool,
    #[command(flatten)]
    database: Database,
    /// Saved MinTx group TSV[.gz] for replay.
    #[arg(long, conflicts_with = "representatives", requires_all = ["representative_selection", "representatives_out", "representative_map_out"])]
    representative_map: Option<PathBuf>,
    /// Replay the saved selection or recover complete markers within groups.
    #[arg(long, requires = "representative_map")]
    representative_selection: Option<Selection>,
    /// Selected full records in input order.
    #[arg(long, requires = "representative_map")]
    representatives_out: Option<PathBuf>,
    /// Updated group TSV[.gz].
    #[arg(long, requires = "representative_map")]
    representative_map_out: Option<PathBuf>,
    /// Worker thread budget.
    #[arg(short,long,default_value_t=NonZeroUsize::new(mintx_v3::DEFAULT_THREADS).unwrap())]
    threads: NonZeroUsize,
    /// Cooperative process RSS budget, e.g. 2G.
    #[arg(long, value_name = "SIZE")]
    max_memory: Option<MemoryLimit>,
    /// Summary TSV[.gz].
    #[arg(short, long)]
    output: PathBuf,
    /// Per-marker evidence TSV[.gz].
    #[arg(long)]
    marker_out: Option<PathBuf>,
}

#[derive(Clone, Copy, Debug, PartialEq, clap::ValueEnum)]
pub enum Selection {
    Standard,
    MarkerAware,
}

#[derive(clap::Args, Debug)]
pub struct Database {
    /// Shared MinTx DB directory (default MINTX_DB_DIR, XDG cache or ~/.cache/mintx/db).
    #[arg(long)]
    pub db_dir: Option<PathBuf>,
    /// Use only local or cached databases.
    #[arg(long)]
    pub no_auto_download_db: bool,
}

pub struct Paths<'a> {
    lineage: &'a str,
    local: Option<&'a Path>,
    root: PathBuf,
    index: PathBuf,
    locks: PathBuf,
    offline: bool,
    output: &'a Path,
    markers: Option<&'a Path>,
}

pub struct Plan<'a> {
    paths: Paths<'a>,
    settings: Settings,
}

pub struct Settings {
    pub code: GeneticCode,
    pub threads: usize,
    pub memory: MemoryLimit,
    pub aware: bool,
    pub include_representatives: bool,
}

impl Database {
    pub fn paths<'a>(
        &self,
        lineage: &'a str,
        output: &'a Path,
        markers: Option<&'a Path>,
    ) -> Result<Paths<'a>> {
        self.paths_with_local(lineage, db::local_lineage(lineage)?, output, markers)
    }

    fn paths_with_local<'a>(
        &self,
        lineage: &'a str,
        local: Option<&'a Path>,
        output: &'a Path,
        markers: Option<&'a Path>,
    ) -> Result<Paths<'a>> {
        let root = crate::swissprot::resolve_db_root(self.db_dir.as_deref())?;
        Ok(Paths {
            lineage,
            local,
            index: root.join("completeness"),
            locks: root.join("locks"),
            root,
            offline: self.no_auto_download_db,
            output,
            markers,
        })
    }
}

impl<'a> Paths<'a> {
    pub fn inputs(&self) -> [(&str, Option<&Path>); 3] {
        [
            ("lineage", self.local),
            ("index", Some(&self.index)),
            ("locks", Some(&self.locks)),
        ]
    }

    pub fn plan(self, settings: Settings) -> Plan<'a> {
        Plan {
            paths: self,
            settings,
        }
    }
}

impl Plan<'_> {
    fn load(&self) -> Result<db::Resource> {
        db::ensure(
            self.paths.lineage,
            Some(&self.paths.root),
            self.paths.offline,
            Duration::from_secs(600),
            Duration::from_millis(500),
            self.settings.memory,
        )
    }
}

const BATCH: usize = 1024;
const BASES: usize = 4 << 20;

impl Assessment for Plan<'_> {
    fn inputs(&self) -> [(&str, Option<&Path>); 3] {
        self.paths.inputs()
    }

    fn outputs(&self) -> [(&str, Option<&Path>); 2] {
        [
            ("completeness-out", Some(self.paths.output)),
            ("marker-out", self.paths.markers),
        ]
    }

    fn evaluate(
        &self,
        sequences: &mut dyn Iterator<Item = &[u8]>,
        choices: Option<&mut [Choice]>,
    ) -> Result<()> {
        let choices = choices.filter(|_| self.settings.include_representatives);
        let mut sequences = sequences.peekable();
        ensure!(
            sequences.peek().is_some(),
            "empty assembly, cannot estimate completeness"
        );
        let db = self.load()?;
        let mut evidence = Evidence::new(&db.index, self.settings.code);
        let mut count = 0;
        let mut ids = self.settings.aware.then(Vec::new);
        loop {
            let mut batch = Vec::new();
            let mut bases = 0;
            while batch.len() < BATCH && bases < BASES {
                let Some(seq) = sequences.next() else { break };
                let selected = choices
                    .as_ref()
                    .is_some_and(|c| c[count].representative == count);
                count += 1;
                bases += seq.len();
                batch.push((format!("tx{count}"), seq, selected));
            }
            if batch.is_empty() {
                break;
            }
            let tx: Vec<_> = batch
                .iter()
                .map(|(id, sequence, representative)| Transcript {
                    id,
                    sequence,
                    representative: *representative,
                })
                .collect();
            evidence.extend(&tx, self.settings.threads, self.settings.memory)?;
            if let Some(ids) = &mut ids {
                ids.extend(batch.into_iter().map(|(id, _, _)| id));
            }
        }
        if let Some(ids) = ids {
            evidence.rerank(
                &ids,
                choices.context("marker-aware selection requires --representatives")?,
                self.settings.memory,
            )?;
        }
        self.report(&db, &evidence)
    }
}

fn next(reader: &mut Reader) -> Result<Option<Record>> {
    let Some(record) = reader.next_record()? else {
        return Ok(None);
    };
    ensure!(record.qual.is_none(), "expected FASTA input");
    ensure!(
        !record.id.is_empty()
            && !record
                .id
                .chars()
                .any(|c| c.is_control() || c.is_whitespace()),
        "invalid FASTA ID"
    );
    ensure!(
        !record.seq.is_empty() && record.seq.iter().all(|c| b"ACGTNRYKMSWBDHV".contains(c)),
        "empty or invalid nucleotide sequence for {}",
        record.id
    );
    Ok(Some(record))
}

pub fn run(args: Args) -> Result<()> {
    evaluate(args, None)
}

/// Use an already validated offline resource without resolving another
/// name or entering the download/cache writer path.
pub fn sample(
    input: PathBuf,
    representatives: PathBuf,
    (output, markers): (PathBuf, PathBuf),
    code: GeneticCode,
    threads: NonZeroUsize,
    max_memory: Option<MemoryLimit>,
    db: db::Resource,
) -> Result<()> {
    let dir = output
        .parent()
        .context("missing marker output directory")?
        .to_owned();
    evaluate(
        Args {
            input,
            representatives: Some(representatives),
            lineage: db.index.name().to_owned(),
            genetic_code: code,
            threads,
            no_codon_rescue: false,
            database: Database {
                db_dir: Some(dir),
                no_auto_download_db: true,
            },
            representative_map: None,
            representative_selection: None,
            representatives_out: None,
            representative_map_out: None,
            max_memory,
            output,
            marker_out: Some(markers),
        },
        Some(&db),
    )
}

pub(crate) fn evaluate(args: Args, offline: Option<&db::Resource>) -> Result<()> {
    let memory = args.max_memory.unwrap_or_default();
    let paths = if offline.is_some() {
        // The resource is already open. Its name is a label, never a path
        // relative to the caller's current directory.
        args.database.paths_with_local(
            &args.lineage,
            None,
            &args.output,
            args.marker_out.as_deref(),
        )?
    } else {
        args.database
            .paths(&args.lineage, &args.output, args.marker_out.as_deref())?
    };
    let plan = paths.plan(Settings {
        code: args.genetic_code,
        threads: args.threads.get(),
        memory,
        aware: args.representative_selection == Some(Selection::MarkerAware),
        include_representatives: args.representatives.is_some()
            || args.representative_map.is_some(),
    });
    let mut inputs = plan.inputs().to_vec();
    inputs.extend([
        ("input", Some(args.input.as_path())),
        ("representatives", args.representatives.as_deref()),
        ("representative-map", args.representative_map.as_deref()),
    ]);
    let mut outputs = plan.outputs().to_vec();
    outputs.extend([
        ("representatives-out", args.representatives_out.as_deref()),
        (
            "representative-map-out",
            args.representative_map_out.as_deref(),
        ),
    ]);
    validate_paths(&inputs, &outputs, None)?;
    crate::validate_catalog_input("--input", &args.input)?;
    if let Some(path) = &args.representatives {
        crate::validate_catalog_input("--representatives", path)?;
    }
    let mut replay = if let Some(path) = &args.representative_map {
        ensure!(
            args.input.is_file(),
            "map replay requires a regular FASTA file"
        );
        crate::validate_catalog_input("--representative-map", path)?;
        Some(replay::Catalog::default())
    } else {
        None
    };
    check_memory(memory, "completeness startup")?;
    let mut reader = Reader::from_path(&args.input)?;
    let mut first = Some(next(&mut reader)?.context("empty input FASTA")?);
    let mut subset = HashMap::new();
    if let Some(path) = &args.representatives {
        let mut reps = Reader::from_path(path)?;
        while let Some(r) = next(&mut reps)? {
            ensure!(
                subset
                    .insert(r.id.clone(), Sha256::digest(&r.seq))
                    .is_none(),
                "duplicate representative ID {}",
                r.id
            );
            if subset.len().is_multiple_of(1024) {
                check_memory(memory, "reading representative labels")?;
            }
        }
        ensure!(!subset.is_empty(), "empty representative FASTA");
    }
    let loaded;
    let db = match offline {
        Some(resource) => resource,
        None => {
            loaded = plan.load()?;
            &loaded
        }
    };
    let mut evidence =
        Evidence::with_codon_rescue(&db.index, args.genetic_code, !args.no_codon_rescue);
    loop {
        let mut batch = Vec::new();
        let mut bases = 0;
        while batch.len() < BATCH && bases < BASES {
            let r = match first.take() {
                Some(r) => r,
                None => match next(&mut reader)? {
                    Some(r) => r,
                    None => break,
                },
            };
            if let Some(catalog) = &mut replay {
                catalog.push(&r);
            }
            let label = subset.remove(&r.id);
            if let Some(hash) = label {
                ensure!(
                    hash == Sha256::digest(&r.seq),
                    "representative sequence differs for {}",
                    r.id
                );
            }
            bases += r.seq.len();
            batch.push((r, label.is_some()));
        }
        if batch.is_empty() {
            break;
        }
        let tx: Vec<_> = batch
            .iter()
            .map(|(r, representative)| Transcript {
                id: &r.id,
                sequence: &r.seq,
                representative: *representative,
            })
            .collect();
        evidence.extend(&tx, args.threads.get(), memory)?;
    }
    if let Some(id) = subset.keys().min() {
        anyhow::bail!("representative {id} is absent from input FASTA");
    }
    let staged = replay
        .map(|catalog| catalog.select(&args, &mut evidence, &plan))
        .transpose()?;
    plan.report(db, &evidence)?;
    if let Some((fasta, map)) = staged {
        fasta.finish()?;
        map.finish()?;
    }
    Ok(())
}

impl Plan<'_> {
    fn report(&self, db: &db::Resource, evidence: &Evidence<'_>) -> Result<()> {
        let estimator = evidence.estimator();
        let count = evidence.transcript_count(false);
        let full = evidence.calls(false);
        let reps = self
            .settings
            .include_representatives
            .then(|| evidence.calls(true));
        check_memory(self.settings.memory, "summarizing completeness")?;
        let mut summary = Output::new(self.paths.output)?;
        write!(
            summary,
            "set\testimator\tlineage\tcreation_date\tsource_sha256\tgenetic_code\ttranscripts\tn"
        )?;
        write!(
            summary,
            "\tC\tS\tD\tF\tM\tC_pct\tS_pct\tD_pct\tF_pct\tM_pct\tcomplete_lost\tto_missing"
        )?;
        for a in STATES {
            for b in STATES {
                write!(summary, "\t{a}_to_{b}")?;
            }
        }
        writeln!(summary, "\tmintx_version")?;
        let subset = reps
            .as_ref()
            .map(|calls| ("representatives", evidence.transcript_count(true), calls));
        for (set, n, calls) in std::iter::once(("full", count, &full)).chain(subset) {
            write!(
                summary,
                "{set}\t{estimator}\t{}\t{}\t{}\t{}\t{n}\t{}",
                db.index.name(),
                db.index.creation_date(),
                db.source,
                self.settings.code.number(),
                calls.len()
            )?;
            counts(&mut summary, calls, &full)?;
        }
        if let Some(path) = self.paths.markers {
            let mut out = Output::new(path)?;
            write!(out, "marker_id")?;
            for label in ["full", "representatives"]
                .into_iter()
                .take(1 + usize::from(reps.is_some()))
            {
                write!(
                    out,
                    "\t{label}_status\t{label}_hit_ids\t{label}_coverage\t{label}_score"
                )?;
            }
            writeln!(out, "\testimator")?;
            for (i, c) in full.iter().enumerate() {
                write!(out, "{}", db.index.marker_id(i))?;
                marker(&mut out, c)?;
                if let Some(subset) = &reps {
                    marker(&mut out, &subset[i])?;
                }
                writeln!(out, "\t{estimator}")?;
            }
            out.finish().context("writing marker table")?;
        }
        summary.finish()?;
        eprintln!(
            "mintx: native completeness estimate for {count} transcripts with {} ({} markers)",
            db.index.name(),
            full.len()
        );
        Ok(())
    }
}

const STATES: [char; 4] = ['S', 'D', 'F', 'M'];

fn counts(w: &mut Output, calls: &[Call], full: &[Call]) -> Result<()> {
    let [s, d, f, m] = STATES.map(|state| calls.iter().filter(|c| c.status == state).count());
    let counts = [s + d, s, d, f, m];
    for n in counts {
        write!(w, "\t{n}")?;
    }
    for n in counts {
        write!(w, "\t{:.4}", 100. * n as f64 / calls.len() as f64)?;
    }
    let pairs = full.iter().zip(calls).map(|(a, b)| (a.status, b.status));
    let lost = pairs
        .clone()
        .filter(|(a, b)| matches!(a, 'S' | 'D') && matches!(b, 'F' | 'M'))
        .count();
    let missing = pairs
        .clone()
        .filter(|(a, b)| *a != 'M' && *b == 'M')
        .count();
    write!(w, "\t{lost}\t{missing}")?;
    for a in STATES {
        for b in STATES {
            write!(
                w,
                "\t{}",
                pairs.clone().filter(|&pair| pair == (a, b)).count()
            )?;
        }
    }
    writeln!(w, "\t{}", env!("CARGO_PKG_VERSION"))?;
    Ok(())
}

fn marker(w: &mut Output, call: &Call) -> Result<()> {
    write!(w, "\t{}", call.status)?;
    for field in 0..3 {
        write!(w, "\t")?;
        for (i, (id, hit)) in call.hits.iter().enumerate() {
            if i > 0 {
                write!(w, ";")?;
            }
            match field {
                0 => write!(w, "{}", id.replace('%', "%25").replace(';', "%3B"))?,
                1 => write!(w, "{:.5}", hit.coverage)?,
                _ => write!(w, "{:.3}", hit.score as f64 / 8.)?,
            }
        }
    }
    Ok(())
}
