//! Frozen declarations. Preserve array order and reject positional JSON and duplicate fields.
use super::*;
use crate::sample::reads::{object, runs};
use serde::Deserializer;

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Plan {
    schema: u8,
    species: String,
    pub taxid: u32,
    #[serde(deserialize_with = "runs")]
    pub libraries: Vec<Declaration>,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Declaration {
    pub sample: String,
    pub tissue: String,
    pub library: String,
    library_type: String,
    taxid: u32,
    pub layout: String,
    pub orientation: String,
    pub trim: Trim,
    pub input_bases: u64,
    #[serde(deserialize_with = "runs")]
    pub runs: Vec<Run>,
}

fn path<'de, D: Deserializer<'de>>(d: D) -> Result<Option<PathBuf>, D::Error> {
    PathBuf::deserialize(d).map(Some)
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Run {
    pub id: String,
    taxid: u32,
    pub source: String,
    #[serde(
        default,
        deserialize_with = "path",
        skip_serializing_if = "Option::is_none"
    )]
    pub left: Option<PathBuf>,
    #[serde(
        default,
        deserialize_with = "path",
        skip_serializing_if = "Option::is_none"
    )]
    pub right: Option<PathBuf>,
    #[serde(default)]
    pub interleaved: bool,
}

fn identifier(id: &str) -> Result<()> {
    ensure!(
        id.as_bytes().first().is_some_and(u8::is_ascii_alphanumeric)
            && id
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b"._-".contains(&b)),
        "invalid ID: {id}"
    );
    Ok(())
}

fn metadata(value: &str) -> Result<()> {
    label(value)?;
    ensure!(
        !matches!(
            value.to_ascii_lowercase().as_str(),
            "." | "-" | "unknown" | "na" | "n/a" | "missing" | "not provided"
        ),
        "missing species or tissue"
    );
    Ok(())
}

impl Plan {
    pub fn open(file: &Path, inputs: &mut Inputs, protected: &mut Vec<PathBuf>) -> Result<Self> {
        inputs.add(file)?;
        let mut de =
            serde_json::Deserializer::from_reader(std::io::BufReader::new(File::open(file)?));
        let mut plan: Self = object(&mut de).context("invalid coassembly plan")?;
        de.end()?;
        metadata(&plan.species)?;
        ensure!(
            plan.schema == 1 && plan.taxid > 0 && !plan.libraries.is_empty(),
            "expected schema 1, positive taxid and libraries"
        );
        let mut samples = HashMap::new();
        let mut libs = HashSet::new();
        let mut ids = HashSet::new();
        for lib in &mut plan.libraries {
            identifier(&lib.sample)?;
            identifier(&lib.library)?;
            metadata(&lib.tissue)?;
            ensure!(
                lib.library_type == "bulk-rna" && lib.taxid == plan.taxid && !lib.runs.is_empty(),
                "expected bulk-rna library with matching taxid and runs"
            );
            ensure!(
                matches!(
                    lib.orientation.as_str(),
                    "unstranded" | "forward" | "reverse"
                ) && matches!(lib.layout.as_str(), "SE" | "PE"),
                "invalid orientation or layout"
            );
            ensure!(
                libs.insert(lib.library.to_ascii_lowercase()),
                "duplicate library ID"
            );
            let meta = (&lib.sample, &lib.tissue);
            ensure!(
                samples
                    .insert(lib.sample.to_ascii_lowercase(), meta)
                    .is_none_or(|m| m == meta),
                "conflicting sample metadata"
            );
            for run in &mut lib.runs {
                identifier(&run.id)?;
                ensure!(
                    ids.insert(run.id.to_ascii_uppercase()),
                    "duplicate run ID {}",
                    run.id
                );
                ensure!(run.taxid == plan.taxid, "inconsistent taxid for {}", run.id);
                if run.source == "accession" {
                    ensure!(
                        crate::accession::accession(Path::new(&run.id)).as_ref() == Some(&run.id)
                            && run.left.is_none()
                            && run.right.is_none()
                            && !run.interleaved,
                        "expected an uppercase public run ID without local inputs"
                    );
                    continue;
                }
                for p in run.left.iter_mut().chain(&mut run.right) {
                    absolute(p)?;
                    ensure!(
                        crate::accession::accession(p).is_none(),
                        "expected a local path"
                    );
                    *p = file.parent().unwrap().join(&*p);
                    inputs.add_read(p, &run.id)?;
                    protected.push(p.clone());
                }
                let left = run.left.as_deref().context("missing left input")?;
                ensure!(
                    matches!(run.source.as_str(), "sra" | "fastq")
                        && (run.source == "sra") == mintx_io::reads::is_archive(left),
                    "source disagrees with path for {}",
                    run.id
                );
                layout(
                    left,
                    run.right.as_deref(),
                    run.interleaved,
                    &lib.layout,
                    lib.trim,
                )?;
            }
        }
        Ok(plan)
    }
}

pub(super) fn layout(
    left: &Path,
    right: Option<&Path>,
    interleaved: bool,
    layout: &str,
    trim: Trim,
) -> Result<()> {
    use mintx_io::reads::{is_archive, validate_layout, validate_trim_quality};
    ensure!(
        !left
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("bam")),
        "expected FASTQ or SRA"
    );
    validate_layout(left, right, interleaved)?;
    validate_trim_quality(left, trim == Trim::On)?;
    ensure!(
        is_archive(left) || (layout == "PE") == (right.is_some() || interleaved),
        "incompatible layout"
    );
    Ok(())
}
