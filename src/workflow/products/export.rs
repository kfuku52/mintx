use super::*;
use crate::sample::state::Inputs;
use mintx_io::output::Output;
use mintx_v3::representatives::complete_orf;
use sha2::{Digest, Sha256};

const FILES: [&str; 11] = [
    "representatives.cdna.fa",
    "representatives.cds.fa",
    "representatives.proteins.fa",
    "isoforms.cdna.fa",
    "isoforms.cds.fa",
    "isoforms.proteins.fa",
    "partial.cds.fa",
    "partial.proteins.fa",
    "partial.tsv",
    "mapping.tsv",
    "groups.tsv",
];

// Preserve literal residues (the nucleotide reader would change protein
// U to T). Keep only ID and hash even for a completely reordered FASTA.
struct Evidence(HashMap<String, [u8; 32]>);
impl Evidence {
    fn open(path: &Path) -> Result<Self> {
        let mut ids = HashMap::new();
        let mut current = None;
        let mut hash = Sha256::new();
        for line in lines(path)? {
            let line = line?;
            if let Some(header) = line.strip_prefix('>') {
                let id = header
                    .split_whitespace()
                    .next()
                    .context("missing coding ID")?;
                if let Some(prev) = current.replace(id.to_owned()) {
                    ensure!(
                        ids.insert(prev, hash.finalize_reset().into()).is_none(),
                        "duplicate coding ID"
                    );
                }
            } else {
                ensure!(
                    current.is_some() && !line.is_empty(),
                    "expected coding FASTA"
                );
                hash.update(line.as_bytes());
            }
        }
        if let Some(prev) = current {
            ensure!(
                ids.insert(prev, hash.finalize().into()).is_none(),
                "duplicate coding ID"
            );
        }
        Ok(Self(ids))
    }
    fn check(&mut self, id: &str, seq: &[u8]) -> Result<()> {
        let hash: [u8; 32] = Sha256::digest(seq).into();
        ensure!(
            self.0.remove(id) == Some(hash),
            "missing or inconsistent coding sequence for {id}"
        );
        Ok(())
    }
}

fn emit(out: &mut [Output], id: &str, seqs: &[&[u8]]) -> Result<()> {
    ensure!(out.len() == seqs.len(), "incorrect product set");
    for (w, s) in out.iter_mut().zip(seqs) {
        writeln!(w, ">{id}")?;
        w.write_all(s)?;
        writeln!(w)?;
    }
    Ok(())
}

// Validate the saved call on the original strand before reorienting
// the whole transcript. Return coordinates in the oriented cDNA.
fn coding(
    seq: &mut [u8],
    o: &[&str],
    code: GeneticCode,
    policy: OrfStarts,
) -> Result<Option<(std::ops::Range<usize>, Vec<u8>)>> {
    let tx = o[0];
    ensure!(
        seq.iter().all(|b| b"ACGTNRYSWKMBDHV".contains(b)),
        "unsupported cDNA base for {tx}"
    );
    let Some(orf) = complete_orf(seq, code, policy) else {
        ensure!(
            o[4] == "uncalled" && o[1..4] == [".", ".", "."] && o[7] == "0",
            "incorrect uncalled ORF for {tx}"
        );
        return Ok(None);
    };
    let (lo, hi) = (orf.interval.start, orf.interval.end);
    let aa = (hi - lo) / 3 - 1;
    ensure!(
        o[4] == "complete"
            && o[1] == if orf.reverse { "-" } else { "+" }
            && o[2].parse::<usize>()? == lo + 1
            && o[3].parse::<usize>()? == hi
            && o[7].parse::<usize>()? == aa,
        "incorrect complete call for {tx}"
    );
    let interval = if orf.reverse {
        let n = seq.len();
        seq.reverse();
        for b in seq.iter_mut() {
            // The k-mer complement collapses ambiguous bases to N.
            // Keep the original IUPAC information across both UTRs.
            *b = match *b {
                b'R' => b'Y',
                b'Y' => b'R',
                b'K' => b'M',
                b'M' => b'K',
                b'B' => b'V',
                b'V' => b'B',
                b'D' => b'H',
                b'H' => b'D',
                b'S' | b'W' => *b,
                base => mintx_kmer::complement_base(base),
            };
        }
        n - hi..n - lo
    } else {
        lo..hi
    };
    // complete_orf uses the table's terminal signals, including
    // dual-use codons. Internal translation uses amino acids.
    let dna = &seq[interval.clone()];
    let mut protein = Vec::with_capacity(aa);
    protein.push(b'M');
    for codon in dna[3..dna.len() - 3].as_chunks::<3>().0 {
        let residue = code.translate(codon).context("invalid codon")?;
        ensure!(residue != b'*', "internal stop in {tx}");
        protein.push(residue);
    }

    Ok(Some((interval, protein)))
}

pub(super) fn run(
    a: &Args,
    sample: &Sample,
    prefix: &str,
    code: GeneticCode,
    policy: OrfStarts,
    stage: &str,
    guard: &CatalogGuard<'_>,
) -> Result<()> {
    let mut pins = Inputs::default();
    let map = sample.artifact(stage, "map.tsv");
    let orfs = sample.artifact("products", "orfs.tsv");
    let catalog = sample.artifact("assembly", "full.fa");
    let cds = Evidence::open(&sample.artifact("products", "cds.fa"))?;
    let proteins = Evidence::open(&sample.artifact("products", "proteins.fa"))?;
    let groups = selection::choose(&map)?;
    let mut source = Catalog {
        map: Table::open(&map, MAP_HEADER)?,
        calls: Table::open(&orfs, ORF_HEADER)?,
        catalog: Fasta::open(&catalog)?,
        cds,
        proteins,
        groups,
    };
    publish_catalog(&a.output, Some(guard), |dir| {
        let paths = FILES.map(|s| dir.join(s));
        let (counts, hashes) =
            mintx_io::output::with_tracked_outputs(paths.iter().cloned(), || {
                let mut w = paths
                    .iter()
                    .map(|p| Output::new(p))
                    .collect::<Result<Vec<_>>>()?;
                let counts = source.write(
                    &mut w,
                    prefix,
                    code,
                    policy,
                    a.min_aa.get(),
                    &sample.summary["provenance"],
                )?;
                for f in w {
                    f.finish()?;
                }
                Ok(counts)
            })?;
        let mut counts = counts;
        counts["prefix"] = json!(a.prefix);
        counts["sample_summary_sha256"] = json!(digest(&sample.root.join("summary.json"))?);
        for (path, expected) in paths.iter().zip(hashes) {
            pins.add(path)?;
            ensure!(digest(path)? == expected, "product changed during export");
            counts["sha256"][path.file_name().unwrap().to_str().unwrap()] = json!(expected);
        }
        save(&dir.join("counts.json"), &counts)?;
        pins.verify()
    })
}

struct Catalog {
    map: Table,
    calls: Table,
    catalog: Fasta,
    cds: Evidence,
    proteins: Evidence,
    groups: BTreeMap<String, selection::Group>,
}

impl Catalog {
    fn write(
        &mut self,
        w: &mut [Output],
        prefix: &str,
        code: GeneticCode,
        policy: OrfStarts,
        min: usize,
        plan: &Value,
    ) -> Result<Value> {
        let Self {
            map,
            calls,
            catalog,
            cds,
            proteins,
            groups,
        } = self;
        let code_number = code.number().to_string();
        let (representatives, rest) = w.split_at_mut(3);
        let (isoform_files, rest) = rest.split_at_mut(3);
        let (partial_files, tables) = rest.split_at_mut(2);
        let [partials, mapping, decisions] = tables else {
            anyhow::bail!("incomplete output set")
        };
        writeln!(
            partials,
            "id\ttranscript\tstrand\tstart\tend\tmissing\taa\tgenetic_code\torf_starts"
        )?;
        writeln!(mapping,"product_id\ttranscript\tgroup\tstrand\tstart\tend\tbaseline_representative\tfinal_representative\tstatus\tpartial_id")?;
        writeln!(decisions,"group\tbaseline_representative\tfinal_representative\tproduct_id\treason\tmembers\tcomplete\tpartial")?;
        let (mut exported, mut isoforms, mut partial) = (0, 0, 0);
        while let Some(r) = catalog.next_record()? {
            let m = map.next_row()?.context("short map")?;
            let o = calls.next_row()?.context("short ORF table")?;
            let tx = &r.id;
            ensure!(
                m[0] == tx
                    && o[0] == tx
                    && m[2].parse::<usize>()? == r.seq.len()
                    && m[3] == o[7]
                    && o[5] == code_number
                    && o[6] == plan["orf_starts"],
                "inconsistent membership or ORF for {tx}"
            );
            let baseline = m[1];
            let group = groups.get_mut(baseline).context("unknown group")?;
            let id = format!("{prefix}{tx}");
            let (mut product, mut partial_id) = (".", ".");
            let status;
            let mut seq = r.seq;
            if let Some((interval, protein)) = coding(&mut seq, &o, code, policy)? {
                let dna = &seq[interval];
                cds.check(tx, dna)?;
                proteins.check(tx, &protein)?;
                let triple = [seq.as_slice(), dna, protein.as_slice()];
                emit(isoform_files, &id, &triple)?;
                isoforms += 1;
                product = &id;
                if group.selected() == tx {
                    emit(representatives, &id, &triple)?;
                    exported += 1;
                    status = "selected";
                } else {
                    status = "complete_nonselected";
                }
            } else {
                if let Some(p) = predict(&seq, code, policy, min) {
                    group.partial += 1;
                    partial += 1;
                    emit(partial_files, &id, &[&p.dna, &p.protein])?;
                    let strand = if p.reverse { "-" } else { "+" };
                    writeln!(
                        partials,
                        "{id}\t{tx}\t{strand}\t{}\t{}\t{}\t{}\t{}\t{}",
                        p.start,
                        p.end,
                        p.missing,
                        p.protein.len(),
                        o[5],
                        o[6]
                    )?;
                    partial_id = &id;
                    status = "partial_nonselected";
                } else {
                    status = "uncalled_nonselected";
                }
            }
            writeln!(
                mapping,
                "{product}\t{tx}\t{baseline}\t{}\t{}\t{}\t{baseline}\t{}\t{status}\t{partial_id}",
                o[1],
                o[2],
                o[3],
                group.selected()
            )?;
        }
        ensure!(
            map.next_row()?.is_none()
                && calls.next_row()?.is_none()
                && cds.0.is_empty()
                && proteins.0.is_empty(),
            "unmatched catalog evidence"
        );
        let mut replacements = 0;
        for (base, g) in groups.iter() {
            let selected = g.selected();
            let id = if selected == "." {
                ".".into()
            } else {
                format!("{prefix}{selected}")
            };
            replacements += usize::from(g.reason() == "alternate_complete");
            writeln!(
                decisions,
                "{base}\t{base}\t{selected}\t{id}\t{}\t{}\t{}\t{}",
                g.reason(),
                g.members,
                g.complete,
                g.partial
            )?;
        }

        Ok(
            json!({"groups":groups.len(),"exported":exported,"isoforms":isoforms,
            "replacements":replacements,"partial_predictions":partial,"min_aa":min,"complete_fallback":true}),
        )
    }
}
