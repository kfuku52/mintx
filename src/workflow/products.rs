mod export;
mod selection;
use super::*;
use mintx_kmer::reverse_complement_sequence;
use mintx_v3::representatives::{GeneticCode, OrfStarts, MAP_HEADER};

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Finished sample directory (plain or gzip).
    #[arg(long)]
    sample: PathBuf,
    /// Optional species prefix for orthogroup IDs.
    #[arg(long)]
    prefix: Option<String>,
    /// Keep complete baseline calls, otherwise select a complete member of that group.
    /// Export matched representative and all-isoform cDNA, CDS and protein sets.
    #[arg(long, conflicts_with = "cds_only")]
    complete_fallback: bool,
    /// Write just representatives.cds.fa, skipping partial ORF prediction.
    #[arg(long, conflicts_with = "min_aa")]
    cds_only: bool,
    /// Minimum predicted partial peptide length.
    #[arg(long, default_value = "50")]
    min_aa: NonZeroUsize,
    #[arg(short, long)]
    output: PathBuf,
}

fn start(c: &[u8], code: GeneticCode, policy: OrfStarts) -> bool {
    c == b"ATG" || (policy == OrfStarts::Table && code.is_start(c))
}

#[derive(Debug)]
struct Partial {
    start: usize,
    end: usize,
    reverse: bool,
    missing: &'static str,
    dna: Vec<u8>,
    protein: Vec<u8>,
}

// Only open ends at a physical transcript boundary count. Ambiguities
// break a segment without supplying an end or a stop.
fn predict(seq: &[u8], code: GeneticCode, policy: OrfStarts, min: usize) -> Option<Partial> {
    let mut best = None;
    let mut rank = (false, 0);
    let rc = reverse_complement_sequence(seq);
    for (reverse, strand) in [(false, seq), (true, rc.as_slice())] {
        for frame in 0..3.min(seq.len()) {
            let mut edge = true;
            let mut first = None;
            let end = frame + (seq.len() - frame) / 3 * 3;
            for pos in (frame..=end).step_by(3) {
                let boundary = pos == end;
                let aa = if boundary {
                    None
                } else {
                    code.translate(&strand[pos..pos + 3])
                };
                if aa.is_some() && aa != Some(b'*') {
                    if first.is_none() && start(&strand[pos..pos + 3], code, policy) {
                        first = Some(pos)
                    }
                    continue;
                }
                let missing = match (first, boundary, edge, aa) {
                    (Some(_), true, _, _) => "3prime",
                    (None, false, true, Some(b'*')) => "5prime",
                    (None, true, true, _) => "both",
                    _ => {
                        edge = false;
                        first = None;
                        continue;
                    }
                };
                let begin = first.unwrap_or(frame);
                let len = (pos - begin) / 3;
                let score = (missing != "both", len);
                if len >= min && score > rank {
                    let stop = if boundary { pos } else { pos + 3 };
                    let mut protein = strand[begin..pos]
                        .as_chunks::<3>()
                        .0
                        .iter()
                        .map(|c| code.translate(c).unwrap())
                        .collect::<Vec<_>>();
                    if first.is_some() {
                        protein[0] = b'M'
                    }
                    let (lo, hi) = if reverse {
                        (seq.len() - stop, seq.len() - begin)
                    } else {
                        (begin, stop)
                    };
                    best = Some(Partial {
                        start: lo + 1,
                        end: hi,
                        reverse,
                        missing,
                        dna: strand[begin..stop].to_vec(),
                        protein,
                    });
                    rank = score;
                }
                edge = false;
                first = None;
            }
        }
    }
    best
}

type Writer = std::io::BufWriter<Box<dyn Write>>;

fn write_pair(pair: &mut [Writer; 2], id: &str, dna: &[u8], protein: &[u8]) -> Result<()> {
    for (f, seq) in pair.iter_mut().zip([dna, protein]) {
        writeln!(f, ">{id}\n{}", std::str::from_utf8(seq)?)?;
    }
    Ok(())
}

// Coding FASTAs are keyed by ID, independently of catalog order. Only
// retain records encountered before their corresponding complete call.
struct Coding {
    records: Fasta,
    pending: HashMap<String, Vec<u8>>,
}

impl Coding {
    fn open(sample: &Sample, name: &str) -> Result<Self> {
        Ok(Self {
            records: Fasta::open(&sample.path("products", name)?)?,
            pending: HashMap::new(),
        })
    }

    fn take(&mut self, tx: &str) -> Result<Option<Vec<u8>>> {
        if let Some(seq) = self.pending.remove(tx) {
            return Ok(Some(seq));
        }
        while let Some(r) = self.records.next_record()? {
            if r.id == tx {
                return Ok(Some(r.seq));
            }
            self.pending.insert(r.id, r.seq);
        }
        Ok(None)
    }

    fn finish(mut self) -> Result<()> {
        ensure!(
            self.pending.is_empty() && self.records.next_record()?.is_none(),
            "unmatched coding products"
        );
        Ok(())
    }
}

pub fn run(a: Args) -> Result<()> {
    let sample = Sample::open(&a.sample)?;
    let prefix = if let Some(p) = &a.prefix {
        ensure!(
            !p.is_empty()
                && p.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_.-".contains(&b)),
            "invalid species prefix"
        );
        format!("{p}_")
    } else {
        String::new()
    };
    let plan = &sample.summary["provenance"];
    let code: GeneticCode = plan["taxonomy"]["genetic_code"]
        .to_string()
        .parse()
        .map_err(anyhow::Error::msg)?;
    let policy: OrfStarts = plan["orf_starts"]
        .as_str()
        .context("missing start policy")?
        .parse()
        .map_err(anyhow::Error::msg)?;
    let stage = if sample.long_only() {
        "long-quant"
    } else {
        "assembly"
    };
    if a.complete_fallback {
        let verified = sample.verified(&a.output)?;
        return export::run(&a, &sample, &prefix, code, policy, stage, &verified);
    }
    let guard = sample.guard(&a.output)?;
    let mut map = Table::open(&sample.path(stage, "map.tsv")?, MAP_HEADER)?;
    let mut orfs = sample.orfs()?;
    let mut catalog = Fasta::open(&sample.catalog()?)?;
    let mut cds = Coding::open(&sample, "cds.fa")?;
    let mut proteins = Coding::open(&sample, "proteins.fa")?;
    let code_number = code.number().to_string();
    publish_catalog(&a.output, guard.as_ref(), |dir| {
        let file = |name: &str| -> Result<Writer> {
            let out: Box<dyn Write> = if a.cds_only && name != "representatives.cds.fa" {
                Box::new(std::io::sink())
            } else {
                Box::new(File::create_new(dir.join(name))?)
            };
            Ok(std::io::BufWriter::new(out))
        };
        let mut complete = [
            file("representatives.cds.fa")?,
            file("representatives.proteins.fa")?,
        ];
        let mut partial = [file("partial.cds.fa")?, file("partial.proteins.fa")?];
        let mut ids = file("mapping.tsv")?;
        let mut calls = file("partial.tsv")?;
        writeln!(
            ids,
            "transcript\trepresentative\tcomplete_id\tstatus\tpartial_id"
        )?;
        writeln!(
            calls,
            "id\ttranscript\tstrand\tstart\tend\tmissing\taa\tgenetic_code\torf_starts"
        )?;
        let (mut exported, mut predicted) = (0, 0);
        let mut total = 0;
        let mut reps = HashSet::new();
        let mut self_mapped = 0;
        while let Some(r) = catalog.next_record()? {
            let m = map.next_row()?.context("incomplete catalog map")?;
            let o = orfs.next_row()?.context("incomplete catalog map")?;
            let tx = &r.id;
            ensure!(
                m[0] == *tx
                    && o[0] == *tx
                    && m[2].parse::<usize>()? == r.seq.len()
                    && m[3] == o[7]
                    && o[5] == code_number
                    && o[6] == plan["orf_starts"],
                "inconsistent membership or ORF for {tx}"
            );
            total += 1;
            let representative = m[0] == m[1];
            reps.insert(m[1].to_owned());
            self_mapped += usize::from(representative);
            let id = format!("{prefix}{tx}");
            let mut complete_id = ".";
            let mut partial_id = ".";
            let mut status = "non_representative";
            if o[4] == "complete" {
                let dna = cds.take(tx)?.context("missing complete CDS")?;
                let aa = proteins.take(tx)?.context("missing protein")?;
                ensure!(
                    aa.len() == o[7].parse::<usize>()? && dna.len() == (aa.len() + 1) * 3,
                    "coding product length mismatch"
                );
                if representative {
                    write_pair(&mut complete, &id, &dna, &aa)?;
                    complete_id = &id;
                    status = "exported";
                    exported += 1;
                }
            } else {
                ensure!(o[4] == "uncalled", "unexpected ORF status");
                if representative {
                    status = "representative_uncalled"
                }
                if a.cds_only {
                    continue;
                }
                if let Some(p) = predict(&r.seq, code, policy, a.min_aa.get()) {
                    let strand = if p.reverse { "-" } else { "+" };
                    write_pair(&mut partial, &id, &p.dna, &p.protein)?;
                    writeln!(
                        calls,
                        "{id}\t{tx}\t{strand}\t{}\t{}\t{}\t{}\t{}\t{}",
                        p.start,
                        p.end,
                        p.missing,
                        p.protein.len(),
                        o[5],
                        o[6]
                    )?;
                    partial_id = &id;
                    predicted += 1;
                }
            }
            writeln!(ids, "{tx}\t{}\t{complete_id}\t{status}\t{partial_id}", m[1])?;
        }
        ensure!(
            total > 0 && map.next_row()?.is_none() && orfs.next_row()?.is_none(),
            "incomplete catalog map"
        );
        // Representatives can follow their members. Catalog IDs are unique,
        // so each self-map accounts for one distinct target in the set.
        ensure!(
            self_mapped == reps.len(),
            "inconsistent membership in catalog map"
        );
        cds.finish()?;
        proteins.finish()?;
        for mut writer in complete.into_iter().chain(partial).chain([ids, calls]) {
            writer.flush()?;
        }
        if a.cds_only {
            eprintln!("mintx: exported {exported} representative CDS, {} representatives lack complete calls",reps.len()-exported);
            return Ok(());
        }
        save(
            &dir.join("counts.json"),
            &json!({"representatives":reps.len(),"exported":exported,
            "uncalled_representatives":reps.len()-exported,"non_representatives":total-reps.len(),"partial_predictions":predicted}),
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn partial_boundaries_and_code() {
        let bacterial = "11".parse().unwrap();
        let dna = format!("GTG{}", "CCC".repeat(20));
        let p = predict(
            &reverse_complement_sequence(dna.as_bytes()),
            bacterial,
            OrfStarts::Table,
            20,
        )
        .unwrap();
        assert!(p.reverse && p.missing == "3prime" && p.protein[0] == b'M');
        assert_eq!((p.start, p.end), (1, dna.len()));
        assert_eq!(
            predict(dna.as_bytes(), bacterial, OrfStarts::Atg, 20)
                .unwrap()
                .missing,
            "both"
        );
        let end = format!("{}TGA", "CCC".repeat(20));
        assert_eq!(
            predict(end.as_bytes(), bacterial, OrfStarts::Table, 20)
                .unwrap()
                .missing,
            "5prime"
        );
        assert_eq!(
            predict(end.as_bytes(), "2".parse().unwrap(), OrfStarts::Atg, 20)
                .unwrap()
                .missing,
            "both"
        );
        assert!(predict(b"CCCNCCC", bacterial, OrfStarts::Atg, 2).is_none());
    }
}
