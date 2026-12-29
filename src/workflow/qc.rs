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

type Group = (u32, &'static str);
type Index = HashMap<u64, Vec<Group>>;
fn index(refs: &Path, labels: &Path) -> Result<Index> {
    let mut groups = HashMap::new();
    let mut labels = Table::open(labels, "reference\ttaxid\tclass")?;
    while let Some(r) = labels.next_row()? {
        let id = r[1].parse::<std::num::NonZeroU32>()?.get();
        let class = ["nuclear", "rRNA", "mitochondrial", "plastid"]
            .into_iter()
            .find(|&value| value == r[2])
            .context("unexpected control class")?;
        ensure!(
            groups.insert(r[0].to_owned(), (id, class)).is_none(),
            "duplicate control label"
        );
    }
    let mut index = Index::new();
    let mut records = Fasta::open(refs)?;
    while let Some(r) = records.next_record()? {
        let group = groups.remove(&r.id).context("missing reference label")?;
        ensure!(
            r.seq.iter().all(|b| b"ACGTRYSWKMBDHVN".contains(b)),
            "invalid control sequence"
        );
        let mut usable = false;
        for_each_canonical_kmer(&r.seq, 21, |_, k| {
            usable = true;
            // Most words belong to one group. Deduplicate across both
            // repeated words and multiple references with the same label.
            let entries = index
                .entry(k.bits as u64)
                .or_insert_with(|| Vec::with_capacity(1));
            if !entries.contains(&group) {
                entries.push(group)
            }
        });
        ensure!(usable, "no usable 21-mers for {}", r.id);
    }
    ensure!(
        groups.is_empty() && !index.is_empty(),
        "unmatched labels or empty controls"
    );
    Ok(index)
}

fn screen(
    out: &mut impl Write,
    tx: &mintx_io::Record,
    index: &Index,
    expected: &HashSet<u32>,
    words: &mut Vec<u64>,
) -> Result<()> {
    words.clear();
    for_each_canonical_kmer(&tx.seq, 21, |_, k| words.push(k.bits as u64));
    words.sort_unstable();
    words.dedup();
    let mut hits = BTreeMap::new();
    for k in words.iter() {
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
    let mut catalog = Fasta::open(&sample.catalog()?)?;
    let mut orfs = sample.orfs()?;
    let mut abundance = sample.abundance_rows()?;
    let mut support = if long {
        Table::open(
            &sample.path("assembly", "long-evidence.tsv")?,
            "transcript\tcluster_reads\tconsensus_reads",
        )?
    } else {
        Table::open(
            &sample.path("assembly", "confidence.tsv")?,
            "transcript\tlength\tsegments\tfragment_bridges\tmean_depth",
        )?
    };
    let controls = a
        .references
        .as_deref()
        .zip(a.labels.as_deref())
        .map(|(r, l)| index(r, l))
        .transpose()?;
    publish(&a.output, |dir| {
        let mut scores = writer(&dir.join("confidence.tsv"))?;
        let mut flags = writer(&dir.join("screen.tsv"))?;
        let mut words = Vec::new();
        writeln!(scores,"transcript\tscore\tsupport_metric\tsupport\tsupport_points\tunits\texpression\texpression_points\torf\tuncertainty\torf_points")?;
        writeln!(
            flags,
            "transcript\ttaxid\tclass\tmatched_21mers\tdistinct_21mers\tfraction\tstrength\tflag"
        )?;
        while let Some(tx) = catalog.next_record()? {
            let s = support.next_row()?.context("missing sample evidence")?;
            let q = abundance.next_row()?.context("missing sample evidence")?;
            let o = orfs.next_row()?.context("missing sample evidence")?;
            ensure!(
                s[0] == tx.id && q[0] == tx.id && o[0] == tx.id,
                "mismatched transcript evidence"
            );
            let (metric, units, depth, expression) = if long {
                ("consensus_reads", "CPM", s[2], q[2])
            } else {
                ("mean_depth", "TPM", s[4], q[3])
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
                screen(&mut flags, &tx, index, &expected, &mut words)?
            } else {
                writeln!(flags, "{}\t.\t.\t.\t.\t.\tunknown\tnot_screened", tx.id)?
            }
        }
        for rows in [&mut support, &mut abundance, &mut orfs] {
            ensure!(rows.next_row()?.is_none(), "trailing sample evidence");
        }
        scores.flush()?;
        flags.flush()?;
        Ok(())
    })
}
