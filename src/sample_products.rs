//! Report coding and contaminant evidence without changing the catalog.
use anyhow::{ensure, Context, Result};
use mintx_io::{open_text, output::Output, Reader};
use mintx_kmer::{for_each_canonical_kmer, reverse_complement_sequence};
use mintx_v3::representatives::{complete_orf, GeneticCode, OrfStarts};
use serde_json::{json, Value};
use std::{
    collections::HashSet,
    io::{BufRead, Write},
    path::Path,
};

const K: usize = 21;
fn controls(args: &super::Args) -> Result<HashSet<u64>> {
    let mut keys = HashSet::new();
    if let Some(path) = &args.contaminants {
        let mut input = Reader::from_path(path)?;
        while let Some(r) = input.next_record()? {
            ensure!(
                r.qual.is_none() && !r.id.is_empty(),
                "expected contaminant FASTA"
            );
            for_each_canonical_kmer(&r.seq, K, |_, k| {
                keys.insert(k.bits as u64);
            });
            args.memory().check("loading contaminant controls")?;
        }
        ensure!(!keys.is_empty(), "no usable contaminant 21-mers");
    }
    Ok(keys)
}

pub fn export(
    args: &super::Args,
    dir: &Path,
    code: GeneticCode,
    starts: OrfStarts,
    selection: &str,
) -> Result<Value> {
    let keys = controls(args)?;
    let motifs = [super::reads::ADAPTER, super::reads::NEXTERA];
    let reverse = motifs.map(reverse_complement_sequence);
    let file = |name: &str| Output::new(&dir.join(args.filename(name)));
    let mut cds = file("cds.fa")?;
    let mut proteins = file("proteins.fa")?;
    let mut orfs = file("orfs.tsv")?;
    let mut screen = file("contamination.tsv")?;
    writeln!(
        orfs,
        "transcript\tstrand\tstart\tend\tcompleteness\tgenetic_code\torf_starts\taa\tuncertainty"
    )?;
    writeln!(screen, "transcript\tadapter\tdistinct_control_21mers\tflag")?;
    let mut reader = Reader::from_path(&args.artifact("assembly", "full.fa"))?;
    let mut map = open_text(&args.artifact(selection, "map.tsv"))?.lines();
    ensure!(
        map.next().transpose()?.as_deref() == Some(mintx_v3::representatives::MAP_HEADER),
        "invalid membership header"
    );
    let (mut n, mut calls, mut flagged, mut uncertain) = (0, 0, 0, 0);
    let mut hits = HashSet::new();
    let id = code.number();
    let policy = match starts {
        OrfStarts::Atg => "atg",
        OrfStarts::Table => "table",
    };
    while let Some(r) = reader.next_record()? {
        if n % 256 == 0 {
            args.memory().check("exporting coding products")?;
        }
        n += 1;
        let tx = &r.id;
        let line = map.next().context("short map")??;
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(
            fields.len() == 4 && fields[0] == tx && fields[2].parse::<usize>()? == r.seq.len(),
            "map does not match FASTA"
        );
        let expected = fields[3].parse::<usize>()?;
        hits.clear();
        if !keys.is_empty() {
            for_each_canonical_kmer(&r.seq, K, |_, k| {
                let key = k.bits as u64;
                if keys.contains(&key) {
                    hits.insert(key);
                }
            });
        }
        let adapter = r
            .seq
            .windows(13)
            .any(|s| motifs.contains(&s) || reverse.iter().any(|m| m == s));
        let flag = adapter || hits.len() >= 3;
        flagged += usize::from(flag);
        writeln!(screen, "{tx}\t{adapter}\t{}\t{flag}", hits.len())?;

        let Some(orf) = complete_orf(&r.seq, code, starts) else {
            ensure!(expected == 0, "missing representative ORF");
            writeln!(
                orfs,
                "{tx}\t.\t.\t.\tuncalled\t{id}\t{policy}\t0\tno_complete_orf_ge100aa"
            )?;
            continue;
        };
        calls += 1;
        let strand = if orf.reverse { "-" } else { "+" };
        let start = orf.interval.start + 1;
        let end = orf.interval.end;
        let slice = &r.seq[orf.interval];
        let rc;
        let dna = if orf.reverse {
            rc = reverse_complement_sequence(slice);
            &rc[..]
        } else {
            slice
        };
        let aa = dna.len() / 3 - 1;
        ensure!(expected == aa, "ORF disagrees with representative map");
        let ambiguity = if orf.strand_tie {
            "strand_tie"
        } else if matches!(id, 27 | 28 | 31) {
            "dual_use_stop"
        } else {
            "predicted"
        };
        uncertain += usize::from(ambiguity != "predicted");
        writeln!(
            orfs,
            "{tx}\t{strand}\t{start}\t{end}\tcomplete\t{id}\t{policy}\t{aa}\t{ambiguity}"
        )?;
        let header=format!(">{tx} strand={strand} start={start} end={end} complete=true code={id} starts={policy} uncertainty={ambiguity}");
        writeln!(cds, "{header}\n{}", std::str::from_utf8(dna)?)?;
        write!(proteins, "{header}\nM")?;
        for codon in dna[3..dna.len() - 3].as_chunks::<3>().0 {
            let residue = code.translate(codon).context("ambiguous codon in CDS")?;
            ensure!(residue != b'*', "internal stop in CDS");
            proteins.write_all(&[residue])?;
        }
        writeln!(proteins)?;
    }
    ensure!(map.next().transpose()?.is_none(), "extra membership rows");
    for w in [cds, proteins, orfs, screen] {
        w.finish()?;
    }
    args.memory().check("finishing coding products")?;
    Ok(
        json!({"transcripts":n,"complete":calls,"uncalled":n-calls,"strand_tie_or_dual_stop":uncertain,
        "contamination":{"flagged":flagged,"control_21mers":keys.len(),"removed":0,
        "scope":"adapter motifs and optional exact control matches only, shared sequence can match"}}),
    )
}

pub fn strand(path: &Path, strands: &[[u64; 2]]) -> Result<Value> {
    let mut lines = open_text(path)?.lines();
    lines.next().context("missing ORF header")??;
    let (mut sense, mut antisense, mut targets) = (0u64, 0u64, 0usize);
    for &[f, r] in strands {
        let line = lines.next().context("missing ORF")??;
        let fields: Vec<_> = line.split('\t').collect();
        ensure!(fields.len() == 9, "invalid ORF row");
        if fields[8] != "predicted" || f + r == 0 {
            continue;
        }
        targets += 1;
        let (a, b) = if fields[1] == "+" { (f, r) } else { (r, f) };
        sense += a;
        antisense += b;
    }
    ensure!(lines.next().transpose()?.is_none(), "extra ORF rows");
    let n = sense + antisense;
    let p = sense as f64 / (n.max(1) as f64);
    let call = if n < 100 || targets < 3 {
        "insufficient"
    } else if p >= 0.8 {
        "forward"
    } else if p <= 0.2 {
        "reverse"
    } else if (0.4..=0.6).contains(&p) {
        "unstranded"
    } else {
        "uncertain"
    };
    Ok(
        json!({"call":call,"sense":sense,"antisense":antisense,"targets":targets,"sense_fraction":(n>0).then_some(p),
        "basis":"R1 of intact pairs or SE reads vs predicted complete ORF at unique loci. PE singletons excluded. Expression and ORF errors may skew this estimate. Fit remains unstranded."}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strand_evidence_follows_coding_orientation_and_excludes_ties() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let path = tmp.path().join("orfs.tsv");
        let mut rows = String::from("header\n");
        for (i, s) in ["+", "-", "-", "+"].iter().enumerate() {
            let reason = if i == 3 { "strand_tie" } else { "predicted" };
            rows += &format!("tx{i}\t{s}\t1\t303\tcomplete\t1\tatg\t100\t{reason}\n");
        }
        std::fs::write(&path, rows)?;
        for (f, b, call) in [
            (60, 0, "forward"),
            (0, 60, "reverse"),
            (30, 30, "unstranded"),
            (40, 20, "uncertain"),
            (1, 0, "insufficient"),
        ] {
            let result = strand(&path, &[[f, b], [b, f], [b, f], [0, 99999]])?;
            assert_eq!(result["call"], call);
            assert_eq!(result["sense"], 3 * f);
            assert_eq!(result["antisense"], 3 * b);
        }
        Ok(())
    }
}
