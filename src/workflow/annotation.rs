use super::*;
use crate::swissprot::{
    parse_diamond_hit, summarize_query_hits, swissprot_accession, DiamondHit,
    DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
};

pub const HEADER: &str = "transcript\talignment_source\thits\taccession\tbitscore\tmargin\tquery_coverage\tguidance\tstatus\tgo\tec\tpfam\tmapping_source";

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Finished sample. Alignments must refer to its full catalog.
    #[arg(long)]
    sample: PathBuf,
    /// Native or DIAMOND 14-column TSV[.gz] with a matching .json sidecar from --bind-query.
    #[arg(long)]
    hits: PathBuf,
    /// Curated accession, go, ec, pfam, source TSV.
    #[arg(long)]
    mapping: PathBuf,
    /// Provenance label for the Swiss-Prot search and release.
    #[arg(long)]
    source: String,
    #[arg(short, long)]
    output: PathBuf,
}

fn digits(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_digit())
}
fn terms(row: &[String]) -> Result<()> {
    label(&row[0])?;
    label(&row[4])?;
    ensure!(row[1..4].iter().any(|s| s != "."), "empty mapping");
    for (i, list) in row[1..4].iter().enumerate() {
        if list == "." {
            continue;
        }
        for term in list.split(';') {
            let valid = match i {
                0 => term
                    .strip_prefix("GO:")
                    .is_some_and(|s| s.len() == 7 && digits(s)),
                1 => {
                    term.split('.').count() == 4
                        && term.split('.').all(|s| digits(s) || s == "-")
                        && !term.starts_with('-')
                }
                _ => term
                    .strip_prefix("PF")
                    .is_some_and(|s| s.len() == 5 && digits(s)),
            };
            ensure!(valid, "invalid mapped term {term}");
        }
    }
    Ok(())
}

fn validate_alignment(h: &DiamondHit, len: usize, mismatch: usize, opens: usize) -> Result<()> {
    ensure!(
        h.qstart > 0
            && h.qend > 0
            && h.qstart.max(h.qend) <= len
            && h.sstart > 0
            && h.send >= h.sstart
            && h.send <= u32::MAX as usize
            && (h.qstart < h.qend) == (h.qframe > 0),
        "invalid Swiss-Prot coordinates"
    );
    let offset = if h.qframe > 0 {
        h.qstart - 1
    } else {
        len - h.qstart
    };
    let nt = h.qstart.abs_diff(h.qend) + 1;
    ensure!(
        h.qframe.unsigned_abs() as usize == offset % 3 + 1 && nt.is_multiple_of(3),
        "Swiss-Prot query span disagrees with translated frame"
    );
    // A column consumes one residue on each side, or a residue and a gap.
    let (query, subject) = (nt / 3, h.send - h.sstart + 1);
    ensure!(
        h.length >= query.max(subject) && h.length - query < subject,
        "impossible translated alignment length"
    );
    let (q_gaps, s_gaps) = (h.length - query, h.length - subject);
    let paired = subject - q_gaps;
    let min_opens = usize::from(q_gaps > 0) + usize::from(s_gaps > 0);
    // Separate gap runs need an intervening residue. DIAMOND can round
    // percent identity to a tenth of a percentage point.
    let max_opens = q_gaps.min(query + 1) + s_gaps.min(subject.saturating_add(1));
    ensure!(
        (min_opens..=max_opens).contains(&opens)
            && mismatch <= paired
            && (h.pident - 100. * (paired - mismatch) as f64 / h.length as f64).abs() <= 0.050001,
        "inconsistent Swiss-Prot gaps, mismatches or percent identity"
    );
    Ok(())
}

// Pin every file before parsing and hashing. Recheck after the last
// output is written so a path replacement cannot relabel earlier evidence.
fn with_evidence(
    a: &Args,
    write: impl FnOnce(&Path, &Path, &mut Value) -> Result<()>,
) -> Result<()> {
    label(&a.source)?;
    let receipt = mintx_io::paths::append_suffix(&a.hits, ".json");
    let mut inputs = crate::sample::state::Inputs::default();
    for path in [
        &a.hits,
        &a.mapping,
        &receipt,
        &a.sample.join("summary.json"),
        &a.sample.join("run.json"),
    ] {
        inputs
            .add(&input(path)?)
            .context("expected sample, mapping and hits with a --bind-query manifest")?;
    }
    let sample = Sample::open(&a.sample)?;
    let guard = sample.guard(&a.output)?;
    let path = sample.artifact("assembly", "full.fa");
    inputs.add(&path)?;
    let binding = evidence(&receipt)?;
    let catalog_hash = if guard.is_some() {
        let name = path.file_name().unwrap().to_str().unwrap();
        sample.summary["stages"]["assembly"]["outputs"][name]["sha256"]
            .as_str()
            .context("missing catalog digest")?
            .to_owned()
    } else {
        digest(&sample.catalog()?)?
    };
    let hits_hash = digest(&a.hits)?;
    let mapping_hash = digest(&a.mapping)?;
    ensure!(
        binding["schema"] == 1 && binding["catalog_sha256"] == catalog_hash,
        "Swiss-Prot search catalog mismatch"
    );
    ensure!(
        binding["hits_sha256"] == hits_hash,
        "Swiss-Prot hits checksum mismatch"
    );
    ensure!(
        binding["genetic_code"].is_u64()
            && binding["genetic_code"] == sample.summary["provenance"]["taxonomy"]["genetic_code"],
        "Swiss-Prot search genetic code mismatch"
    );
    inputs.verify()?;
    let margin = match binding.get("top_hit_min_bitscore_margin") {
        Some(value) => value
            .as_f64()
            .filter(|m| m.is_finite() && *m >= 0.)
            .context("invalid search bitscore margin")?,
        None => DEFAULT_TOP_HIT_MIN_BITSCORE_MARGIN,
    };
    let mut record = json!({"top_hit_min_bitscore_margin":margin,"sample":sample.root.canonicalize()?,"catalog_sha256":catalog_hash,
            "hits_sha256":hits_hash,"mapping_sha256":mapping_hash,"source":a.source,
            "genetic_code":binding["genetic_code"],"search":binding});
    publish_catalog(&a.output, guard.as_ref(), |dir| {
        write(dir, &path, &mut record)?;
        save(&dir.join("annotation.json"), &record)?;
        inputs.verify()
    })
}

pub fn run(a: Args) -> Result<()> {
    with_evidence(&a, |dir, path, record| {
        let mut reader = Fasta::open(path)?;
        let mut catalog = Vec::new();
        while let Some(r) = reader.next_record()? {
            catalog.push((r.id, r.seq.len()));
        }
        drop(reader);
        let margin = record["top_hit_min_bitscore_margin"]
            .as_f64()
            .context("missing margin")?;
        let lengths: HashMap<_, _> = catalog
            .iter()
            .map(|(id, len)| (id.as_str(), *len))
            .collect();
        let mut map = HashMap::new();
        for r in table(&a.mapping, "accession\tgo\tec\tpfam\tsource")? {
            terms(&r)?;
            ensure!(
                map.insert(r[0].clone(), r).is_none(),
                "duplicate accession mapping"
            );
        }
        let mut evidence = writer(&dir.join("alignments.tsv"))?;
        let mut hits: HashMap<String, Vec<DiamondHit>> = HashMap::new();
        for line in lines(&a.hits)? {
            let line = line?;
            let f = fields(&line, 14)?;
            let h = parse_diamond_hit(&line)?;
            label(&swissprot_accession(&h.sseqid))?;
            let len = lengths
                .get(h.qseqid.as_str())
                .context("unknown alignment query")?;
            validate_alignment(&h, *len, f[4].parse()?, f[5].parse()?)?;
            ensure!(
                h.bitscore >= 0. && number(f[10])? <= 1e-5,
                "invalid Swiss-Prot scores"
            );
            hits.entry(h.qseqid.clone()).or_default().push(h);
            writeln!(evidence, "{line}")?;
        }
        evidence.flush()?;
        let mut out = writer(&dir.join("annotations.tsv"))?;
        writeln!(out, "{HEADER}")?;
        let (mut mapped, mut aligned) = (0, 0);
        for (tx, len) in &catalog {
            let list = hits.get(tx).map_or(&[][..], Vec::as_slice);
            let s = summarize_query_hits(*len, list, margin);
            let (id, status, values) = if s.hits == 0 {
                (".", "no_hit", ".\t.\t.\t.".into())
            } else {
                aligned += 1;
                let id = s.top_accession.as_str();
                if let Some(row) = map.get(id) {
                    mapped += 1;
                    let status = if s.protein_guidance_class == "strong_unique"
                        && s.top_query_cover_fraction >= 0.5
                    {
                        "inferred"
                    } else {
                        "inferred_uncertain"
                    };
                    (id, status, row[1..].join("\t"))
                } else {
                    (id, "unmapped", ".\t.\t.\t.".into())
                }
            };
            writeln!(
                out,
                "{}\t{}\t{}\t{id}\t{}\t{}\t{:.6}\t{}\t{status}\t{values}",
                tx,
                a.source,
                s.hits,
                s.top_bitscore,
                s.top_bitscore_margin,
                s.top_query_cover_fraction,
                s.protein_guidance_class
            )?;
        }
        out.flush()?;
        record["alignments_sha256"] = json!(digest(&dir.join("alignments.tsv"))?);
        record["annotations_sha256"] = json!(digest(&dir.join("annotations.tsv"))?);
        record["total"] = json!(catalog.len());
        record["aligned"] = json!(aligned);
        record["mapped"] = json!(mapped);
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn changed_evidence_cannot_be_published_under_a_later_digest() -> Result<()> {
        for changed in ["assembly/full.fa", "hits.tsv", "map.tsv", "hits.tsv.json"] {
            let root = tempfile::tempdir()?;
            let d = root.path();
            fs::create_dir(d.join("assembly"))?;
            let catalog = d.join("assembly/full.fa");
            fs::write(&catalog, ">tx\nATG\n")?;
            let a = Args {
                sample: d.to_owned(),
                hits: d.join("hits.tsv"),
                mapping: d.join("map.tsv"),
                source: "test".into(),
                output: d.join("out"),
            };
            fs::write(&a.hits, "hits")?;
            fs::write(&a.mapping, "map")?;
            let sha = digest(&catalog)?;
            let plan = json!({"taxonomy":{"genetic_code":1}});
            save(&d.join("run.json"), &plan)?;
            save(
                &d.join("summary.json"),
                &json!({"schema":1,"provenance":plan,
                "validation":{"catalog_map":"matched"},
                "stages":{"assembly":{"outputs":{"full.fa":{"sha256":sha}}}}}),
            )?;
            save(
                &d.join("hits.tsv.json"),
                &json!({"schema":1,"genetic_code":1,
                "catalog_sha256":sha,"hits_sha256":digest(&a.hits)?}),
            )?;
            let result = with_evidence(&a, |_, _, _| {
                fs::rename(d.join(changed), d.join("moved"))?;
                fs::write(d.join(changed), "replacement")?;
                Ok(())
            });
            assert!(result.unwrap_err().to_string().contains("input changed"));
            assert!(!a.output.exists());
            assert_eq!(fs::read(d.join(changed))?, b"replacement");
        }
        Ok(())
    }
}
