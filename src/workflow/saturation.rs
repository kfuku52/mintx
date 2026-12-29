use super::*;
use crate::sample::reads::{self, Trim};
use clap::Parser;
use mintx_io::reads::{Fragment, Reads};
use mintx_v3::{representatives::GeneticCode, Config, Organism, ReadLimit};
use sha2::{Digest, Sha256};
use std::{cell::RefCell, rc::Rc};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Local manifest. Only the short library is used.
    #[arg(long)]
    manifest: PathBuf,
    /// Increasing retained read limits, e.g. 100000,500000,1000000.
    #[arg(long, value_delimiter = ',', required = true)]
    depths: Vec<u64>,
    /// Optional offline marker lineage directory or tar.gz.
    #[arg(long)]
    lineage: Option<PathBuf>,
    #[arg(long, default_value = "1")]
    genetic_code: GeneticCode,
    #[arg(long, default_value = "eukaryote")]
    organism: Organism,
    #[arg(short, long, default_value = "0")]
    k: usize,
    #[arg(short='l',long,default_value_t=mintx_v3::DEFAULT_MIN_LEN)]
    min_len: usize,
    #[arg(short, long, default_value = "4")]
    threads: NonZeroUsize,
    #[arg(short, long)]
    output: PathBuf,
}

fn assess(
    a: &Args,
    dir: &Path,
    fasta: &Path,
    limit: u64,
    db: &crate::db::Resource,
    products: &mut crate::sample::state::Inputs,
) -> Result<String> {
    let out = dir.join(format!("{limit}.markers.tsv"));
    let args = [
        "mintx".into(),
        "completeness".into(),
        format!("--input={}", fasta.display()),
        format!("--lineage={}", db.index.name()),
        "--no-auto-download-db".into(),
        format!("--db-dir={}", dir.join("db").display()),
        format!("--threads={}", a.threads),
        format!("--genetic-code={}", a.genetic_code.number()),
        format!("--output={}", out.display()),
    ];
    let crate::Command::Completeness(c) = crate::Cli::try_parse_from(args)?.command else {
        unreachable!()
    };
    produce(products, &[&out], || {
        crate::completeness::evaluate(c, Some(db))
    })?;
    let mut data = lines(&out)?;
    let col = data
        .next()
        .context("missing marker header")??
        .split('\t')
        .position(|x| x == "C_pct")
        .context("missing C_pct")?;
    let row = data.next().context("missing marker result")??;
    Ok(row
        .split('\t')
        .nth(col)
        .context("short marker result")?
        .to_owned())
}

// Hash exactly the whole fragments accepted by the inner read limit.
// Each deeper pass must reproduce the preceding pass at its actual
// boundary, which can fall one read short of the requested paired limit.
#[derive(Default)]
struct Prefix {
    reads: u64,
    hash: Sha256,
}

impl Prefix {
    fn add(&mut self, f: &Fragment) {
        self.hash.update([u8::from(f.right.is_some())]);
        for r in std::iter::once(&f.left).chain(&f.right) {
            self.reads += 1;
            self.hash.update((r.seq.len() as u64).to_le_bytes());
            self.hash.update(&r.seq);
            self.hash.update([u8::from(r.qual.is_some())]);
            if let Some(q) = &r.qual {
                self.hash.update(q);
            }
        }
    }
}

pub fn run(a: Args) -> Result<()> {
    ensure!(
        a.depths.len() >= 2 && a.depths[0] > 0 && a.depths.windows(2).all(|p| p[0] < p[1]),
        "need increasing positive depths"
    );
    let mut local = manifest::Local::open(&a.manifest)?;
    // Use a single in-memory offline index for the entire series. There
    // is no cache writer under the result directory or in the user's DB.
    let lineage = if let Some(p) = &a.lineage {
        let p = absolute(p)?;
        let directory = p.is_dir();
        if directory {
            local.inputs.add_lineage(&p)?;
        } else {
            local.inputs.add(&p)?;
        }
        let source = crate::db::fingerprint(&p)?;
        let index = if directory {
            crate::db::directory(&p, Default::default(), &source)?
        } else {
            crate::db::archive(&p, Default::default())?
        };
        local.inputs.verify()?;
        Some(crate::db::Resource { index, source })
    } else {
        None
    };
    let short = local.manifest.short().context("short library required")?;
    let _guard = local
        .manifest
        .needs_vdb()
        .then(mintx_io::reads::offline_vdb)
        .transpose()?;
    publish(&a.output, |dir| {
        let mut products = crate::sample::state::Inputs::default();
        let mut out = Vec::new();
        writeln!(
            out,
            "read_limit\tactual_reads\tbases\ttranscripts\ttranscript_bases\tC_pct"
        )?;
        let mut previous = Prefix::default();
        for &limit in &a.depths {
            local.inputs.verify()?;
            let report = dir.join(format!("{limit}.report.tsv"));
            let mut cfg = Config::new(&short.runs[0].left, dir.join(format!("{limit}.fa")));
            cfg.report = Some(report.clone());
            cfg.k = a.k;
            cfg.min_len = a.min_len;
            cfg.organism = a.organism;
            cfg.genetic_code = a.genetic_code;
            cfg.threads = a.threads.get();
            let (stream, _) = reads::stream(short, Trim::Auto);
            let mut limited = stream.with_limit(Some(ReadLimit::Reads(limit)));
            let last = previous.reads;
            let expected = previous.hash.finalize();
            let prefix = Rc::new(RefCell::new(Prefix::default()));
            let state = prefix.clone();
            let checked = Reads::from_fragments(move |f| {
                if !limited.next_fragment_into(f)? {
                    return Ok(false);
                }
                let mut p = state.borrow_mut();
                let checking = p.reads < last;
                p.add(f);
                if checking && p.reads >= last {
                    ensure!(
                        p.reads == last && p.hash.clone().finalize() == expected,
                        "retained read prefix changed at depth {limit}"
                    );
                }
                Ok(true)
            });
            let stats = produce(&mut products, &[&cfg.output, &report], || {
                mintx_v3::assemble_stream(&cfg, checked)
            })?;
            previous = prefix.take();
            let r = crate::sample::assembly_report(&report)?;
            let n = r["input_records"].as_u64().context("missing depth")?;
            ensure!(
                n == previous.reads && n > last && n <= limit,
                "depth {limit} adds no retained reads, check library size and mate boundaries"
            );
            let markers = if let Some(db) = lineage.as_ref().filter(|_| stats.output_records > 0) {
                assess(&a, dir, &cfg.output, limit, db, &mut products)?
            } else {
                ".".into()
            };
            writeln!(
                out,
                "{limit}\t{n}\t{}\t{}\t{}\t{markers}",
                r["input_bases"], stats.output_records, stats.output_bases
            )?;
        }
        write_file(&dir.join("curve.tsv"), None, |f| Ok(f.write_all(&out)?))?;
        products.verify()?;
        local.inputs.verify()
    })
}
