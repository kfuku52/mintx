use super::*;
use std::{cmp::Reverse, num::NonZeroU32, time::Duration};

const ENA_FIELDS: usize = 17;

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
    let fields = COLUMNS[..ENA_FIELDS].join(",");
    format!("https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query={encoded}&fields={fields}&format=tsv&limit=0")
}

// Keep one normalized line per run until ranking. The field names define
// both the projection from the input header and the order in runs.tsv.
macro_rules! columns {
    ($($field:ident),+) => {
        const COLUMNS: &[&str] = &[$(stringify!($field)),+];
        struct Row<'a> { $($field: &'a str),+ }
        impl<'a> Row<'a> {
            fn from_values(mut values: impl Iterator<Item = &'a str>) -> Self {
                // Only called with the complete projection in COLUMNS order.
                Self { $($field: values.next().unwrap()),+ }
            }
            fn unpack(line: &'a str) -> Self {
                Self::from_values(line.split('\t'))
            }
            fn pack(&self) -> String {
                [$(self.$field),+].join("\t")
            }
        }
    };
}

columns!(
    study_accession,
    secondary_study_accession,
    sample_accession,
    secondary_sample_accession,
    run_accession,
    tax_id,
    scientific_name,
    tissue_type,
    dev_stage,
    sample_title,
    library_strategy,
    library_source,
    library_selection,
    library_layout,
    instrument_platform,
    read_count,
    base_count,
    species_tax_id,
    q30_fraction,
    left,
    right
);

fn parse(
    mut rows: impl Iterator<Item = std::io::Result<String>>,
    remote: bool,
) -> Result<Vec<String>> {
    let header = rows.next().context("missing ENA header")??;
    let names: Vec<_> = header.split('\t').collect();
    let mut seen = HashSet::new();
    for key in &names {
        label(key)?;
        ensure!(seen.insert(*key), "duplicate column {key}");
    }
    for &key in &COLUMNS[..ENA_FIELDS] {
        if remote || matches!(key, "run_accession" | "tax_id") {
            ensure!(seen.contains(key), "missing ENA column {key}");
        }
    }
    let columns: Vec<_> = COLUMNS
        .iter()
        .enumerate()
        .map(|(i, key)| {
            if remote && i >= ENA_FIELDS {
                None
            } else {
                names.iter().position(|name| name == key)
            }
        })
        .collect();
    rows.map(|line| {
        let line = line?;
        let values = fields(&line, names.len())?;
        let row = Row::from_values(columns.iter().map(|i| i.map_or("", |i| values[i].trim())));
        accession(row.run_accession)?;
        Ok(row.pack())
    })
    .collect()
}

fn fetch(filter: &str) -> Result<Vec<String>> {
    let body = crate::http::get(&url(filter), 512 * 1024 * 1024, Duration::from_secs(300))
        .context("ENA read_run query failed")?;
    parse(std::io::Cursor::new(body).lines(), true)
}

fn collect(a: &Args) -> Result<Vec<String>> {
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
                .map(|r| Row::unpack(r))
                .all(|r| r.study_accession == p || r.secondary_study_accession == p),
            "ENA project mismatch"
        );
        return Ok(rows);
    }
    if let Some(id) = a.taxid {
        let rows = fetch(&format!("tax_eq({id})"))?;
        let id = id.to_string();
        ensure!(
            rows.iter().all(|r| Row::unpack(r).tax_id == id),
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
            let run = Row::unpack(&row).run_accession;
            ensure!(
                group.iter().any(|id| id == run) && wanted.remove(run),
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

struct Ranked<'a> {
    run: &'a str,
    row: std::borrow::Cow<'a, str>,
    project: &'a str,
    biosample: &'a str,
    species: u32,
    score: i32,
    reason: String,
    components: String,
    job: Option<Selected>,
}
fn rank<'a>(
    line: &'a str,
    input: Row<'a>,
    measured: Option<String>,
    base: &Path,
    species_map: Option<&HashMap<u32, u32>>,
) -> Result<Ranked<'a>> {
    let run = input.run_accession;
    fn preferred<'a>(prefix: &str, primary: &'a str, secondary: &'a str) -> &'a str {
        if secondary.starts_with(prefix) || primary.is_empty() {
            secondary
        } else {
            primary
        }
    }
    let project = preferred(
        "PRJ",
        input.study_accession,
        input.secondary_study_accession,
    );
    let biosample = preferred(
        "SAM",
        input.sample_accession,
        input.secondary_sample_accession,
    );
    let mut row = input;
    if let Some(q) = &measured {
        ensure!(row.q30_fraction.is_empty(), "duplicate Q30 for {run}");
        row.q30_fraction = q;
    }
    let path = |s: &str| -> Result<Option<PathBuf>> {
        if s.is_empty() {
            return Ok(None);
        }
        absolute(Path::new(s))?;
        Ok(Some(absolute(&base.join(s))?))
    };
    let (left, right) = (path(row.left)?, path(row.right)?);
    let taxid = optional::<NonZeroU32>(row.tax_id)?;
    let supplied = optional::<NonZeroU32>(row.species_tax_id)?.map(NonZeroU32::get);
    let species_text;
    let group = match species_map {
        Some(map) => {
            let resolved = taxid.and_then(|v| map.get(&v.get()).copied());
            ensure!(
                supplied.is_none() || supplied == resolved,
                "species_tax_id conflicts with taxdump for {}",
                run
            );
            if let Some(id) = resolved {
                species_text = id.to_string();
                row.species_tax_id = &species_text;
            }
            resolved
        }
        None => supplied.or(taxid.map(NonZeroU32::get)),
    };
    let species = group.unwrap_or_default();
    let bases = optional::<u64>(row.base_count)?;
    let reads = optional::<u64>(row.read_count)?;
    let mut excluded = vec![];
    if taxid.is_none() {
        excluded.push("missing_taxid")
    } else if group.is_none() {
        excluded.push("unresolved_species")
    }
    if !row.library_strategy.eq_ignore_ascii_case("RNA-Seq") {
        excluded.push("strategy")
    }
    if !row.library_source.eq_ignore_ascii_case("TRANSCRIPTOMIC") {
        excluded.push("source")
    }
    if !matches!(
        row.instrument_platform.to_ascii_uppercase().as_str(),
        "ILLUMINA" | "DNBSEQ" | "BGISEQ" | "MGISEQ" | "ION_TORRENT"
    ) {
        excluded.push("unsupported_platform")
    }
    let mut prep = format!("{} {}", row.library_selection, row.sample_title);
    prep.make_ascii_lowercase();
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
    let layout = match row.library_layout.to_ascii_uppercase().as_str() {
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
        ("project", project),
        ("biosample", biosample),
        ("scientific_name", row.scientific_name),
        ("tissue_type", row.tissue_type),
        ("dev_stage", row.dev_stage),
        ("library_selection", row.library_selection),
        ("sample_title", row.sample_title),
        ("read_count", row.read_count),
        ("base_count", row.base_count),
    ];
    let missing: Vec<_> = keys
        .into_iter()
        .filter_map(|(key, value)| value.is_empty().then_some(key))
        .collect();
    let completeness = (keys.len() - missing.len()) as i32;
    let q = if row.q30_fraction.is_empty() {
        None
    } else {
        Some((quality(row.q30_fraction)? * 20.).round() as i32)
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
    if let Some(path) = &left {
        row.left = path.to_str().context("expected UTF-8 path")?;
    }
    if let Some(path) = &right {
        row.right = path.to_str().context("expected UTF-8 path")?;
    }
    // Most public runs have no local overrides. Reuse the projected line.
    let row = if measured.is_some() || species_map.is_some() || left.is_some() || right.is_some() {
        row.pack().into()
    } else {
        line.into()
    };
    let job = if excluded.is_empty() {
        let s = Selected {
            run: run.to_owned(),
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
        run,
        row,
        project,
        biosample,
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
            if let Some(id) = optional::<NonZeroU32>(Row::unpack(row).tax_id)? {
                ids.insert(id.get());
            }
        }
        Some(crate::sample::taxonomy::species_ids(&absolute(dir)?, &ids)?)
    } else {
        None
    };
    let mut evidence = HashMap::new();
    if let Some(path) = &a.quality {
        let mut quality_rows = Table::open(path, "run_accession\tq30_fraction")?;
        while let Some(r) = quality_rows.next_row()? {
            quality(r[1])?;
            ensure!(
                evidence.insert(r[0].to_owned(), r[1].to_owned()).is_none(),
                "duplicate quality evidence"
            );
        }
    }
    let base = a
        .input
        .as_deref()
        .and_then(Path::parent)
        .unwrap_or(Path::new("."));
    let mut ids = HashSet::with_capacity(rows.len());
    let mut ranked = Vec::with_capacity(rows.len());
    for line in &rows {
        let row = Row::unpack(line);
        let id = row.run_accession;
        ensure!(ids.insert(id), "duplicate run {id}");
        ranked.push(rank(
            line,
            row,
            evidence.remove(id),
            base,
            species_map.as_ref(),
        )?);
    }
    ensure!(evidence.is_empty(), "quality data for unknown run");
    drop(ids);
    // Unique run IDs make the ordering total.
    ranked.sort_unstable_by_key(|r| (r.species, r.job.is_none(), Reverse(r.score), r.run));
    publish(&a.output, |dir| {
        let mut out = writer(&dir.join("runs.tsv"))?;
        writeln!(
            out,
            "{}\tproject\tbiosample\tgroup_taxid\trank\tscore\tcomponents\texclusions\tselected",
            COLUMNS.join("\t")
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
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{count}\t{}\t{}\t{}\t{choose}",
                r.row, r.project, r.biosample, r.species, r.score, r.components, r.reason
            )?;
        }
        out.flush()?;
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
