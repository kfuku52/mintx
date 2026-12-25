//! Standalone FASTA front end and tabular reporting.
use crate::db;
use anyhow::{ensure, Context, Result};
use mintx_io::{output::Output, paths::validate_paths, Reader, Record};
use mintx_v3::{
    completeness::{check_memory, Call, Evidence, Transcript, FORMAT},
    genetic_code::GeneticCode,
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
    /// Shared MinTx DB directory.
    #[arg(long)]
    db_dir: Option<PathBuf>,
    /// Use only local lineage sources or cached indexes.
    #[arg(long)]
    no_auto_download_db: bool,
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
    let lineage = Path::new(&args.lineage);
    let root = crate::swissprot::resolve_db_root(args.db_dir.as_deref())?;
    validate_paths(
        &[
            ("input", Some(&args.input)),
            ("representatives", args.representatives.as_deref()),
            ("lineage", lineage.try_exists()?.then_some(lineage)),
            ("index", Some(&root.join("completeness"))),
            ("locks", Some(&root.join("locks"))),
        ],
        &[
            ("output", Some(&args.output)),
            ("marker-out", args.marker_out.as_deref()),
        ],
        None,
    )?;
    let memory = args.max_memory.unwrap_or_default();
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
    let nrep = subset.len();
    let db = db::ensure(
        &args.lineage,
        args.db_dir.as_deref(),
        args.no_auto_download_db,
        Duration::from_secs(600),
        Duration::from_millis(500),
        memory,
    )?;
    let mut evidence = Evidence::new(&db.index, args.genetic_code);
    let mut count = 0;
    loop {
        let mut batch = Vec::new();
        let mut bases = 0;
        while batch.len() < 1024 && bases < 4 << 20 {
            let r = match first.take() {
                Some(r) => r,
                None => match next(&mut reader)? {
                    Some(r) => r,
                    None => break,
                },
            };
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
        count += tx.len();
    }
    if let Some(id) = subset.keys().min() {
        anyhow::bail!("representative {id} is absent from input FASTA");
    }
    let full = evidence.calls(false);
    let reps = args.representatives.as_ref().map(|_| evidence.calls(true));
    check_memory(memory, "summarizing completeness")?;
    let mut summary = Output::new(&args.output)?;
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
    for (set, n, calls) in [
        ("full", count, Some(&full)),
        ("representatives", nrep, reps.as_ref()),
    ] {
        let Some(calls) = calls else {
            continue;
        };
        write!(
            summary,
            "{set}\t{FORMAT}-estimate\t{}\t{}\t{}\t{}\t{n}\t{}",
            db.index.name(),
            db.index.creation_date(),
            db.source,
            args.genetic_code.number(),
            calls.len()
        )?;
        counts(&mut summary, calls, &full)?;
    }
    if let Some(path) = &args.marker_out {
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
            writeln!(out, "\t{FORMAT}-estimate")?;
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
