use super::*;
use crate::sample::reads::{self, Trim};
use manifest::Local;
use mintx_v3::{Library, Organism};

pub const HEADER: &str =
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments";

#[derive(clap::Args, Debug)]
pub struct Args {
    /// One explicit, unique-ID nucleotide catalog shared across all samples.
    #[arg(long)]
    transcripts: PathBuf,
    /// TaxID of the catalog. Must match every sample.
    #[arg(long)]
    taxid: std::num::NonZeroU32,
    /// Local short-read manifests in column order. Repeat at least twice.
    #[arg(long, required = true)]
    manifest: Vec<PathBuf>,
    /// Optional design labels, one per manifest, in order.
    #[arg(long)]
    condition: Vec<String>,
    #[arg(long, default_value = "eukaryote")]
    organism: Organism,
    #[arg(short, long, default_value = "4")]
    threads: NonZeroUsize,
    #[arg(short, long)]
    output: PathBuf,
}

struct Column {
    name: String,
    length: Vec<f64>,
    counts: Vec<f64>,
    tpm: Vec<f64>,
    scaled: Vec<f64>,
    runs: Value,
}
fn fit(
    a: &Args,
    local: &Local,
    catalog: &[mintx_io::Record],
    dir: &Path,
    outputs: &mut crate::sample::state::Inputs,
    index: usize,
) -> Result<Column> {
    let s = local.manifest.short().context("short library required")?;
    let _guard = local
        .manifest
        .needs_vdb()
        .then(mintx_io::reads::offline_vdb)
        .transpose()?;
    let (stream, reports) = reads::stream(s, Trim::Auto);
    let out = dir.join(format!("{index:04}.tsv"));
    let fit = produce(outputs, &[&out], || {
        mintx_v3::quant::quantify_catalog(
            &a.transcripts,
            (Library::new(&s.runs[0].left, None), stream),
            &out,
            a.threads.get(),
            None,
            Default::default(),
            a.organism,
        )
    })?;
    ensure!(
        reports.borrow().len() == s.runs.len() && fit.stats.assigned > 0,
        "missing runs or no assigned fragments for {}",
        local.name()?
    );
    let rows = table(&out, HEADER)?;
    ensure!(rows.len() == catalog.len(), "incomplete quantification");
    let mut col = Column {
        name: local.name()?,
        runs: serde_json::to_value(&*reports.borrow())?,
        length: vec![],
        counts: vec![],
        tpm: vec![],
        scaled: vec![],
    };
    for (r, tx) in rows.iter().zip(catalog) {
        ensure!(
            r[0] == tx.id && r[1].parse::<usize>()? == tx.seq.len(),
            "catalog order or length mismatch"
        );
        let len = number(&r[2])?;
        ensure!(len > 0., "zero effective length");
        col.length.push(len);
        col.tpm.push(number(&r[3])?);
        col.counts.push(number(&r[4])?);
    }
    let tolerance = (catalog.len() + 1) as f64 * 1e-6;
    ensure!(
        (col.counts.iter().sum::<f64>() - fit.stats.assigned as f64).abs() <= tolerance
            && (col.tpm.iter().sum::<f64>() - 1e6).abs() <= tolerance,
        "inconsistent quantification totals"
    );
    Ok(col)
}

fn scale(cols: &mut [Column]) {
    let means: Vec<f64> = (0..cols[0].length.len())
        .map(|i| cols.iter().map(|c| c.length[i]).sum::<f64>() / cols.len() as f64)
        .collect();
    for c in cols {
        let weights: Vec<_> = means.iter().zip(&c.tpm).map(|(m, t)| m * t).collect();
        let factor = c.counts.iter().sum::<f64>() / weights.iter().sum::<f64>();
        c.scaled = weights.iter().map(|v| v * factor).collect();
    }
}

pub fn run(a: Args) -> Result<()> {
    let n = a.manifest.len();
    ensure!(
        n >= 2 && (a.condition.is_empty() || a.condition.len() == n),
        "need at least two manifests and matching condition labels"
    );
    let mut pinned = crate::sample::state::Inputs::default();
    pinned.add(&input(&a.transcripts)?)?;
    let hash = digest(&a.transcripts)?;
    let catalog = fasta(&a.transcripts)?;
    ensure!(
        !catalog.is_empty()
            && catalog
                .iter()
                .all(|r| r.seq.iter().all(|b| b"ACGTRYSWKMBDHVN".contains(b))),
        "invalid nucleotide catalog"
    );
    let mut files = HashSet::new();
    files.insert(same_file::Handle::from_path(&a.transcripts)?);
    let mut names = HashSet::new();
    let mut locals = vec![];
    for p in &a.manifest {
        let l = Local::open(p)?;
        ensure!(
            l.manifest.taxid == a.taxid.get(),
            "mixed species or catalog TaxID mismatch"
        );
        ensure!(l.manifest.short().is_some(), "missing short library");
        ensure!(
            names.insert(l.name()?) && l.name()? != "transcript",
            "duplicate or reserved sample ID"
        );
        for path in &l.reads {
            ensure!(
                files.insert(same_file::Handle::from_path(path)?),
                "duplicate read or catalog input"
            );
        }
        locals.push(l);
    }
    publish(&a.output, |dir| {
        let mut outputs = crate::sample::state::Inputs::default();
        let mut meta = Vec::new();
        writeln!(
            meta,
            "sample\ttaxid\tcondition\tmanifest\tcatalog_sha256\tlibrary\tlayout"
        )?;
        let mut cols = vec![];
        let mut samples = Vec::new();
        for (i, l) in locals.iter().enumerate() {
            let condition = if let Some(c) = a.condition.get(i) {
                label(c)?;
                c
            } else {
                "."
            };
            let m = serde_json::to_value(&l.manifest)?;
            let short = m.get("short").unwrap_or(&m);
            let library = short["library"].as_str().context("missing library")?;
            label(library)?;
            let layout = short["layout"].as_str().context("missing layout")?;
            writeln!(
                meta,
                "{}\t{}\t{condition}\t{}\t{hash}\t{library}\t{layout}",
                l.name()?,
                l.manifest.taxid,
                l.path.display()
            )?;
            pinned.verify()?;
            l.inputs.verify()?;
            let column = fit(&a, l, &catalog, dir, &mut outputs, i + 1)?;
            samples.push(json!({
                "sample":column.name, "condition":condition, "manifest":l.path,
                "manifest_sha256":digest(&l.path)?, "runs":column.runs,
                "file":format!("{:04}.tsv",i+1)
            }));
            cols.push(column);
        }
        write_file(&dir.join("samples.tsv"), None, |f| Ok(f.write_all(&meta)?))?;
        scale(&mut cols);
        for name in [
            "counts",
            "integer_counts",
            "tpm",
            "effective_length",
            "length_scaled",
            "length_scaled_integer",
        ] {
            let mut out =
                std::io::BufWriter::new(File::create_new(dir.join(format!("{name}.tsv")))?);
            write!(out, "transcript")?;
            for c in &cols {
                write!(out, "\t{}", c.name)?
            }
            writeln!(out)?;
            for (i, tx) in catalog.iter().enumerate() {
                write!(out, "{}", tx.id)?;
                for c in &cols {
                    match name {
                        "counts" => write!(out, "\t{:.6}", c.counts[i])?,
                        "integer_counts" => write!(out, "\t{:.0}", c.counts[i].round())?,
                        "tpm" => write!(out, "\t{:.6}", c.tpm[i])?,
                        "effective_length" => write!(out, "\t{:.6}", c.length[i])?,
                        "length_scaled" => write!(out, "\t{:.6}", c.scaled[i])?,
                        _ => write!(out, "\t{:.0}", c.scaled[i].round())?,
                    }
                }
                writeln!(out)?;
            }
            out.flush()?;
        }
        let organism = match a.organism {
            Organism::Eukaryote => "eukaryote",
            Organism::Prokaryote => "prokaryote",
        };
        save(
            &dir.join("quant.json"),
            &json!({
                "schema":1, "version":env!("CARGO_PKG_VERSION"), "executable_sha256":digest(&std::env::current_exe()?)?,
                "catalog":absolute(&a.transcripts)?, "catalog_sha256":hash, "taxid":a.taxid,
                "organism":organism,"threads":a.threads,"trim":"auto","samples":samples,
                "counts_from_abundance":"lengthScaledTPM"
            }),
        )?;
        outputs.verify()?;
        for l in locals {
            l.inputs.verify()?
        }
        pinned.verify()?;
        ensure!(
            hash == digest(&a.transcripts)?,
            "catalog changed during quantification"
        );
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mean_effective_lengths_then_library_rescaling() {
        let col = |length, counts| Column {
            name: String::new(),
            runs: Value::Null,
            length,
            counts,
            tpm: vec![500000., 500000.],
            scaled: vec![],
        };
        let mut cols = [
            col(vec![100., 200.], vec![10., 20.]),
            col(vec![50., 250.], vec![2.5, 12.5]),
        ];
        scale(&mut cols);
        for (c, total) in cols.iter().zip([30., 15.]) {
            assert!((c.scaled[0] - total / 4.).abs() < 1e-9);
            assert!((c.scaled.iter().sum::<f64>() - total).abs() < 1e-9);
        }
    }
}
