use super::*;
use mintx_kmer::for_each_canonical_kmer;

#[derive(clap::Args, Debug)]
pub struct Args {
    /// Finished sample directory.
    #[arg(long)]
    sample: PathBuf,
    /// Local nucleotide control FASTA[.gz].
    #[arg(long, requires = "labels")]
    references: Option<PathBuf>,
    /// reference, taxid, class TSV. Use nuclear, rRNA, mitochondrial or plastid.
    #[arg(long, requires = "references")]
    labels: Option<PathBuf>,
    /// Accepted taxon IDs in the label vocabulary. Defaults to sample and species.
    #[arg(long, value_delimiter = ',', requires = "labels")]
    expected: Vec<std::num::NonZeroU32>,
    #[arg(short, long)]
    output: PathBuf,
}

fn keys(seq: &[u8]) -> HashSet<u64> {
    let mut set = HashSet::new();
    for_each_canonical_kmer(seq, 21, |_, k| {
        set.insert(k.bits as u64);
    });
    set
}
type Group = (u32, &'static str);
type Index = HashMap<u64, Vec<Group>>;
fn index(refs: &Path, labels: &Path) -> Result<Index> {
    let mut groups = HashMap::new();
    for r in table(labels, "reference\ttaxid\tclass")? {
        let id = r[1].parse::<std::num::NonZeroU32>()?.get();
        let class = ["nuclear", "rRNA", "mitochondrial", "plastid"]
            .into_iter()
            .find(|&value| value == r[2])
            .context("unexpected control class")?;
        ensure!(
            groups.insert(r[0].clone(), (id, class)).is_none(),
            "duplicate control label"
        );
    }
    let mut index = Index::new();
    for r in fasta(refs)? {
        let group = groups.remove(&r.id).context("missing reference label")?;
        ensure!(
            r.seq.iter().all(|b| b"ACGTRYSWKMBDHVN".contains(b)),
            "invalid control sequence"
        );
        let words = keys(&r.seq);
        ensure!(!words.is_empty(), "no usable 21-mers for {}", r.id);
        for word in words {
            let entries = index.entry(word).or_default();
            if !entries.contains(&group) {
                entries.push(group)
            }
        }
    }
    ensure!(
        groups.is_empty() && !index.is_empty(),
        "unmatched labels or empty controls"
    );
    Ok(index)
}

fn screen(
    out: &mut File,
    tx: &mintx_io::Record,
    index: &Index,
    expected: &HashSet<u32>,
) -> Result<()> {
    let words = keys(&tx.seq);
    let mut hits = BTreeMap::new();
    for k in &words {
        if let Some(groups) = index.get(k) {
            for group in groups {
                *hits.entry(group).or_insert(0usize) += 1
            }
        }
    }
    let mut ranked: Vec<_> = hits.into_iter().collect();
    ranked.sort_by_key(|(_, n)| std::cmp::Reverse(*n));
    let total = words.len();
    if ranked.is_empty() {
        writeln!(out, "{}\t.\t.\t0\t{total}\t.\tunknown\tno_match", tx.id)?;
    }
    let ambiguous = ranked.iter().filter(|(_, n)| *n >= 3).count() > 1;
    for ((tax, class), n) in ranked {
        let strength = if n < 3 {
            "weak"
        } else if ambiguous {
            "ambiguous"
        } else {
            "supported"
        };
        let flag = if n < 3 {
            "unknown"
        } else if expected.contains(tax) {
            "expected"
        } else {
            "possible_contaminant"
        };
        writeln!(
            out,
            "{}\t{tax}\t{class}\t{n}\t{total}\t{:.6}\t{strength}\t{flag}",
            tx.id,
            n as f64 / total as f64
        )?;
    }
    Ok(())
}

pub fn run(a: Args) -> Result<()> {
    let sample = Sample::open(&a.sample)?;
    let long = sample.long_only();
    let mut expected: HashSet<u32> = a.expected.iter().map(|n| n.get()).collect();
    if expected.is_empty() {
        let tax = &sample.summary["provenance"]["taxonomy"];
        for key in ["input_taxid", "taxid", "species_taxid"] {
            if let Some(v) = tax[key].as_u64() {
                expected.insert(u32::try_from(v)?);
            }
        }
    }
    ensure!(!expected.is_empty(), "no expected taxon");
    let catalog = fasta(&sample.catalog()?)?;
    let orfs = sample.orfs()?;
    let abundance = sample.abundance()?;
    let support = if long {
        table(
            &sample.path("assembly", "long-evidence.tsv")?,
            "transcript\tcluster_reads\tconsensus_reads",
        )?
    } else {
        table(
            &sample.path("assembly", "confidence.tsv")?,
            "transcript\tlength\tsegments\tfragment_bridges\tmean_depth",
        )?
    };
    ensure!(
        [orfs.len(), abundance.len(), support.len()]
            .iter()
            .all(|n| *n == catalog.len()),
        "missing sample evidence"
    );
    let controls = a
        .references
        .as_deref()
        .zip(a.labels.as_deref())
        .map(|(r, l)| index(r, l))
        .transpose()?;
    publish(&a.output, |dir| {
        let mut scores = File::create_new(dir.join("confidence.tsv"))?;
        let mut flags = File::create_new(dir.join("screen.tsv"))?;
        writeln!(scores,"transcript\tscore\tsupport_metric\tsupport\tsupport_points\tunits\texpression\texpression_points\torf\tuncertainty\torf_points")?;
        writeln!(
            flags,
            "transcript\ttaxid\tclass\tmatched_21mers\tdistinct_21mers\tfraction\tstrength\tflag"
        )?;
        for (i, tx) in catalog.iter().enumerate() {
            let (s, q, o) = (&support[i], &abundance[i], &orfs[i]);
            ensure!(
                s[0] == tx.id && q[0] == tx.id && o[0] == tx.id,
                "mismatched transcript evidence"
            );
            let (metric, units, depth, expression) = if long {
                ("consensus_reads", "CPM", &s[2], &q[2])
            } else {
                ("mean_depth", "TPM", &s[4], &q[3])
            };
            let depth = number(depth)?;
            let expression = number(expression)?;
            let sp = if depth >= 5. {
                2
            } else {
                u8::from(depth >= 2.)
            };
            let ep = if expression >= 1. {
                2
            } else {
                u8::from(expression > 0.)
            };
            let op = if o[4] == "complete" {
                if o[8] == "predicted" {
                    2
                } else {
                    1
                }
            } else {
                0
            };
            writeln!(
                scores,
                "{}\t{}\t{metric}\t{depth}\t{sp}\t{units}\t{expression}\t{ep}\t{}\t{}\t{op}",
                tx.id,
                sp + ep + op,
                o[4],
                o[8]
            )?;
            if let Some(index) = &controls {
                screen(&mut flags, tx, index, &expected)?
            } else {
                writeln!(flags, "{}\t.\t.\t.\t.\t.\tunknown\tnot_screened", tx.id)?
            }
        }
        Ok(())
    })
}
