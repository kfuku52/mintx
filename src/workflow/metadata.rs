use super::*;
use std::{cmp::Reverse, num::NonZeroU32, time::Duration};

const ENA: &str = concat!(
    "study_accession,secondary_study_accession,sample_accession,secondary_sample_accession,",
    "run_accession,tax_id,scientific_name,tissue_type,dev_stage,sample_title,library_strategy,",
    "library_source,library_selection,library_layout,instrument_platform,read_count,base_count"
);
const EXTRA: &str = "species_tax_id,q30_fraction,left,right";

#[derive(clap::Args, Debug)]
#[command(group(clap::ArgGroup::new("source").required(true).args(["input","runs","run_list","project","taxid"])))]
pub struct Args {
    /// Frozen ENA TSV[.gz], optionally with species_tax_id, q30_fraction, left, right.
    #[arg(long)]
    input: Option<PathBuf>,
    /// Public run accessions (comma separated or repeated).
    #[arg(long, value_delimiter = ',', alias = "run")]
    runs: Vec<String>,
    /// One public run accession per line.
    #[arg(long)]
    run_list: Option<PathBuf>,
    /// ENA study or BioProject accession.
    #[arg(long)]
    project: Option<String>,
    /// Exact NCBI taxonomy ID.
    #[arg(long)]
    taxid: Option<NonZeroU32>,
    /// Group strains by species using local nodes.dmp and optional merged.dmp.
    #[arg(long)]
    taxdump: Option<PathBuf>,
    /// Additional measured run_accession and q30_fraction TSV.
    #[arg(long)]
    quality: Option<PathBuf>,
    /// Select at most N eligible runs per species. Default ranks only.
    #[arg(long)]
    select: Option<NonZeroUsize>,
    /// New directory for runs.tsv and selection.json.
    #[arg(short, long)]
    output: PathBuf,
}

fn valid(id: &str, prefixes: &[&str]) -> bool {
    prefixes.iter().any(|p| {
        id.strip_prefix(p).is_some_and(|n| {
            !n.is_empty() && n.len() <= 16 && n.bytes().all(|b| b.is_ascii_digit())
        })
    })
}
fn accession(s: &str) -> Result<()> {
    ensure!(
        valid(s, &["SRR", "ERR", "DRR"]),
        "invalid run accession {s}"
    );
    Ok(())
}

fn url(filter: &str) -> String {
    let encoded: String = filter
        .bytes()
        .map(|b| {
            if b.is_ascii_alphanumeric() || b == b'_' {
                (b as char).to_string()
            } else {
                format!("%{b:02X}")
            }
        })
        .collect();
    format!("https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query={encoded}&fields={ENA}&format=tsv&limit=0")
}

type Row = BTreeMap<String, String>;
fn parse(
    mut rows: impl Iterator<Item = std::io::Result<String>>,
    remote: bool,
) -> Result<Vec<Row>> {
    let header = rows.next().context("missing ENA header")??;
    let names: Vec<_> = header.split('\t').collect();
    let mut seen = HashSet::new();
    for key in &names {
        label(key)?;
        ensure!(seen.insert(*key), "duplicate column {key}");
    }
    for key in ENA.split(',') {
        if remote || matches!(key, "run_accession" | "tax_id") {
            ensure!(seen.contains(key), "missing ENA column {key}");
        }
    }
    rows.map(|line| {
        let line = line?;
        let values = fields(&line, names.len())?;
        let mut row: Row = ENA
            .split(',')
            .chain(EXTRA.split(','))
            .map(|k| (k.to_owned(), String::new()))
            .collect();
        for (key, value) in names.iter().zip(values) {
            if let Some(v) = row.get_mut(*key) {
                if !remote || ENA.split(',').any(|k| k == *key) {
                    *v = value.trim().to_string();
                }
            }
        }
        accession(&row["run_accession"])?;
        Ok(row)
    })
    .collect()
}

fn fetch(filter: &str) -> Result<Vec<Row>> {
    let body = crate::http::get(&url(filter), 512 * 1024 * 1024, Duration::from_secs(300))
        .context("ENA read_run query failed")?;
    parse(std::io::Cursor::new(body).lines(), true)
}

fn collect(a: &Args) -> Result<Vec<Row>> {
    if let Some(p) = &a.input {
        return parse(lines(p)?, false);
    }
    if let Some(p) = &a.project {
        ensure!(
            valid(p, &["PRJNA", "PRJEB", "PRJDB", "SRP", "ERP", "DRP"]),
            "invalid BioProject or study"
        );
        let rows = fetch(&format!(
            "study_accession=\"{p}\" OR secondary_study_accession=\"{p}\""
        ))?;
        ensure!(
            rows.iter()
                .all(|r| &r["study_accession"] == p || &r["secondary_study_accession"] == p),
            "ENA project mismatch"
        );
        return Ok(rows);
    }
    if let Some(id) = a.taxid {
        let rows = fetch(&format!("tax_eq({id})"))?;
        ensure!(
            rows.iter().all(|r| r["tax_id"] == id.to_string()),
            "ENA TaxID mismatch"
        );
        return Ok(rows);
    }
    let runs = if let Some(path) = &a.run_list {
        lines(path)?.collect::<std::io::Result<Vec<_>>>()?
    } else {
        a.runs.clone()
    };
    let mut wanted = HashSet::new();
    for id in &runs {
        accession(id)?;
        ensure!(wanted.insert(id.as_str()), "duplicate requested run {id}");
    }
    let mut rows = vec![];
    for group in runs.chunks(40) {
        let query = group
            .iter()
            .map(|r| format!("run_accession=\"{r}\""))
            .collect::<Vec<_>>()
            .join(" OR ");
        for row in fetch(&query)? {
            ensure!(
                group.contains(&row["run_accession"])
                    && wanted.remove(row["run_accession"].as_str()),
                "unexpected ENA run"
            );
            rows.push(row);
        }
    }
    ensure!(wanted.is_empty(), "missing ENA runs: {wanted:?}");
    Ok(rows)
}

#[derive(Serialize, Deserialize, Debug, Clone, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Selected {
    pub run: String,
    pub taxid: NonZeroU32,
    pub layout: String,
    pub left: Option<PathBuf>,
    pub right: Option<PathBuf>,
    pub bases: Option<u64>,
}

// Public accessions supply their own files. A local PE library needs two
// FASTQs or one archive, since selection doesn't declare interleaving.
fn layout_error(layout: &str, left: Option<&Path>, right: Option<&Path>) -> Option<&'static str> {
    let Some(left) = left else {
        return right.is_some().then_some("missing_left");
    };
    if std::iter::once(left)
        .chain(right)
        .any(|p| p.extension().is_some_and(|s| s.eq_ignore_ascii_case("bam")))
        || mintx_io::reads::validate_layout(left, right, false).is_err()
        || right == Some(left)
    {
        return Some("invalid_local_reads");
    }
    if layout == "PE" && right.is_none() && !mintx_io::reads::is_archive(left) {
        return Some("missing_fastq_mate");
    }
    (layout == "SE" && right.is_some()).then_some("unexpected_mate")
}

impl Selected {
    pub fn validate(&self) -> Result<()> {
        accession(&self.run)?;
        ensure!(self.bases != Some(0), "zero selected depth");
        ensure!(
            matches!(self.layout.as_str(), "SE" | "PE")
                && layout_error(&self.layout, self.left.as_deref(), self.right.as_deref())
                    .is_none(),
            "invalid selected layout"
        );
        for path in self.left.iter().chain(&self.right) {
            ensure!(absolute(path)? == *path, "expected absolute selected input")
        }
        Ok(())
    }
}
fn optional<T: std::str::FromStr>(s: &str) -> Result<Option<T>> {
    if s.is_empty() {
        Ok(None)
    } else {
        ensure!(
            s.bytes().all(|b| b.is_ascii_digit()),
            "invalid numeric field {s}"
        );
        Ok(Some(
            s.parse()
                .ok()
                .with_context(|| format!("invalid metadata number {s}"))?,
        ))
    }
}
fn quality(s: &str) -> Result<f64> {
    let v = number(s)?;
    ensure!(v <= 1., "Q30 must be a measured fraction");
    Ok(v)
}

struct Ranked {
    row: Row,
    species: u32,
    score: i32,
    reason: String,
    components: String,
    job: Option<Selected>,
}
fn rank(mut row: Row, base: &Path, species_map: Option<&HashMap<u32, u32>>) -> Result<Ranked> {
    for (name, prefix, primary, secondary) in [
        (
            "project",
            "PRJ",
            "study_accession",
            "secondary_study_accession",
        ),
        (
            "biosample",
            "SAM",
            "sample_accession",
            "secondary_sample_accession",
        ),
    ] {
        let id = if row[secondary].starts_with(prefix) || row[primary].is_empty() {
            secondary
        } else {
            primary
        };
        row.insert(name.into(), row[id].clone());
    }
    for key in ["left", "right"] {
        if !row[key].is_empty() {
            let p = Path::new(&row[key]);
            absolute(p)?;
            row.insert(
                key.into(),
                absolute(&base.join(p))?.to_str().unwrap().into(),
            );
        }
    }
    let taxid = optional::<NonZeroU32>(&row["tax_id"])?;
    let supplied = optional::<NonZeroU32>(&row["species_tax_id"])?.map(NonZeroU32::get);
    let group = match species_map {
        Some(map) => {
            let resolved = taxid.and_then(|v| map.get(&v.get()).copied());
            ensure!(
                supplied.is_none() || supplied == resolved,
                "species_tax_id conflicts with taxdump for {}",
                row["run_accession"]
            );
            if let Some(id) = resolved {
                row.insert("species_tax_id".into(), id.to_string());
            }
            resolved
        }
        None => supplied.or(taxid.map(NonZeroU32::get)),
    };
    let species = group.unwrap_or_default();
    let bases = optional::<u64>(&row["base_count"])?;
    let reads = optional::<u64>(&row["read_count"])?;
    let mut excluded = vec![];
    if taxid.is_none() {
        excluded.push("missing_taxid")
    } else if group.is_none() {
        excluded.push("unresolved_species")
    }
    if !row["library_strategy"].eq_ignore_ascii_case("RNA-Seq") {
        excluded.push("strategy")
    }
    if !row["library_source"].eq_ignore_ascii_case("TRANSCRIPTOMIC") {
        excluded.push("source")
    }
    if !matches!(
        row["instrument_platform"].to_ascii_uppercase().as_str(),
        "ILLUMINA" | "DNBSEQ" | "BGISEQ" | "MGISEQ" | "ION_TORRENT"
    ) {
        excluded.push("unsupported_platform")
    }
    let prep = format!("{} {}", row["library_selection"], row["sample_title"]).to_ascii_lowercase();
    if [
        "single cell",
        "single_cell",
        "singlecell",
        "single_nucleus",
        "singlenucleus",
        "single nuclei",
        "single-nuclei",
        "sc-rna",
        "sn-rna",
        "10x chromium",
        "single-cell",
        "single nucleus",
        "single-nucleus",
        "scrna",
        "snrna",
        "small rna",
        "small-rna",
        "mirna",
        "10x genomics",
        "umi-based",
    ]
    .iter()
    .any(|s| prep.contains(s))
    {
        excluded.push("incompatible_prep")
    }
    let layout = match row["library_layout"].to_ascii_uppercase().as_str() {
        "PAIRED" | "PE" => "PE",
        "SINGLE" | "SE" => "SE",
        _ => {
            excluded.push("layout");
            "unknown"
        }
    };
    if reads == Some(0) || bases == Some(0) {
        excluded.push("zero_depth")
    }
    let path = |k: &str| (!row[k].is_empty()).then(|| PathBuf::from(&row[k]));
    let (left, right) = (path("left"), path("right"));
    if let Some(reason) = layout_error(layout, left.as_deref(), right.as_deref()) {
        excluded.push(reason);
    }
    let library = if excluded.is_empty() {
        if layout == "PE" {
            25
        } else {
            20
        }
    } else {
        0
    };
    let depth = bases.or_else(|| reads.map(|n| n.saturating_mul(100)));
    let d = depth.map_or(0, |b| {
        ((1. + b as f64 / 1e6).log2() * 3.).min(45.).round() as i32
    });
    let keys = [
        "project",
        "biosample",
        "scientific_name",
        "tissue_type",
        "dev_stage",
        "library_selection",
        "sample_title",
        "read_count",
        "base_count",
    ];
    let missing: Vec<_> = keys.into_iter().filter(|k| row[*k].is_empty()).collect();
    let completeness = (keys.len() - missing.len()) as i32;
    let q = if row["q30_fraction"].is_empty() {
        None
    } else {
        Some((quality(&row["q30_fraction"])? * 20.).round() as i32)
    };
    let components = format!(
        "library={library} depth={d} ({}) fields={completeness} Q30={} missing={}",
        if bases.is_some() {
            "bases"
        } else if reads.is_some() {
            "reads_x100"
        } else {
            "unknown"
        },
        q.map_or("unknown".into(), |v| v.to_string()),
        missing.join(",")
    );
    let score = library + d + completeness + q.unwrap_or_default();
    let job = if excluded.is_empty() {
        let s = Selected {
            run: row["run_accession"].clone(),
            taxid: taxid.unwrap(),
            layout: layout.into(),
            left,
            right,
            bases,
        };
        s.validate()?;
        Some(s)
    } else {
        None
    };
    Ok(Ranked {
        row,
        species,
        score,
        reason: excluded.join(","),
        components,
        job,
    })
}

pub fn run(a: Args) -> Result<()> {
    let rows = collect(&a)?;
    ensure!(!rows.is_empty(), "no matching ENA runs");
    let species_map = if let Some(dir) = &a.taxdump {
        let mut ids = HashSet::new();
        for row in &rows {
            if let Some(id) = optional::<NonZeroU32>(&row["tax_id"])? {
                ids.insert(id.get());
            }
        }
        Some(crate::sample::taxonomy::species_ids(&absolute(dir)?, &ids)?)
    } else {
        None
    };
    let mut evidence = HashMap::new();
    if let Some(path) = &a.quality {
        for r in table(path, "run_accession\tq30_fraction")? {
            quality(&r[1])?;
            ensure!(
                evidence.insert(r[0].clone(), r[1].clone()).is_none(),
                "duplicate quality evidence"
            );
        }
    }
    let base = a
        .input
        .as_deref()
        .and_then(Path::parent)
        .unwrap_or(Path::new("."));
    let mut ids = HashSet::new();
    let mut ranked = vec![];
    for mut row in rows {
        let id = &row["run_accession"];
        ensure!(ids.insert(id.clone()), "duplicate run {id}");
        if let Some(q) = evidence.remove(id) {
            ensure!(row["q30_fraction"].is_empty(), "duplicate Q30 for {id}");
            row.insert("q30_fraction".into(), q);
        }
        ranked.push(rank(row, base, species_map.as_ref())?);
    }
    ensure!(evidence.is_empty(), "quality data for unknown run");
    ranked.sort_by(|a, b| {
        let priority = |r: &Ranked| (r.species, r.job.is_none(), Reverse(r.score));
        priority(a)
            .cmp(&priority(b))
            .then_with(|| a.row["run_accession"].cmp(&b.row["run_accession"]))
    });
    publish(&a.output, |dir| {
        let mut out = File::create_new(dir.join("runs.tsv"))?;
        let keys: Vec<_> = ENA
            .split(',')
            .chain(EXTRA.split(','))
            .chain(["project", "biosample"])
            .collect();
        writeln!(
            out,
            "{}\tgroup_taxid\trank\tscore\tcomponents\texclusions\tselected",
            keys.join("\t")
        )?;
        let mut selected = vec![];
        let mut counts = HashMap::new();
        for r in ranked {
            let count = counts.entry(r.species).or_insert(0);
            *count += 1;
            let choose = r.job.is_some() && *count <= a.select.map_or(0, NonZeroUsize::get);
            if choose {
                selected.push(r.job.unwrap())
            }
            let row = keys
                .iter()
                .map(|k| r.row[*k].as_str())
                .collect::<Vec<_>>()
                .join("\t");
            writeln!(
                out,
                "{row}\t{}\t{count}\t{}\t{}\t{}\t{choose}",
                r.species, r.score, r.components, r.reason
            )?;
        }
        save(&dir.join("selection.json"), &selected)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn portal_filters_are_encoded_and_unlimited() {
        let q = url("tax_eq(9606) OR run_accession=\"ERR1\"");
        assert!(q.contains("tax_eq%289606%29%20OR%20run_accession%3D%22ERR1%22"));
        assert!(q.ends_with("&limit=0"));
        assert!(!q.contains("library_name"));
        assert!(parse(
            std::io::Cursor::new("run_accession\ttax_id\nERR1\t1\n").lines(),
            true
        )
        .is_err());
    }
}
