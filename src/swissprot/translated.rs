//! Handle translation tables rejected by DIAMOND blastx. Search translated
//! frames as separate protein queries and restore the nucleotide TSV schema.
use std::collections::HashSet;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use anyhow::{ensure, Context, Result};
use mintx_v3::genetic_code::GeneticCode;

use super::{
    diamond_line_context, for_each_fasta_record, parse_diamond_scores, translated_frame, FRAMES,
};

pub(super) fn search(
    input: &Path,
    evidence: &Path,
    code: GeneticCode,
    blastp: impl FnOnce(&Path, &Path) -> Result<()>,
) -> Result<()> {
    let staging = tempfile::tempdir()?;
    let proteins = staging.path().join("frames.fa");
    let hits = staging.path().join("hits.tsv");
    let mut fasta = BufWriter::new(File::create(&proteins)?);
    let mut ordinal = 0usize;
    let mut residues = Vec::new();
    let mut has_frames = false;
    for_each_fasta_record(input, |record| {
        for frame in FRAMES {
            residues.clear();
            residues
                .extend(translated_frame(&record.seq, code, frame).map(|aa| aa.unwrap_or(b'X')));
            if !residues.is_empty() {
                has_frames = true;
                writeln!(
                    fasta,
                    ">{ordinal}:{}:{frame}:{}",
                    record.seq.len(),
                    record.id
                )?;
                fasta.write_all(&residues)?;
                writeln!(fasta)?;
            }
        }
        ordinal += 1;
        Ok(())
    })?;
    fasta.flush()?;
    drop(fasta);

    let parent = evidence
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut output = tempfile::NamedTempFile::new_in(parent)?;
    if has_frames {
        blastp(&proteins, &hits)?;
        let file =
            File::open(&hits).with_context(|| format!("failed to open {}", hits.display()))?;
        let mut writer = BufWriter::new(output.as_file_mut());
        restore(&hits, BufReader::new(file), &mut writer)?;
        writer.flush()?;
    }
    output.persist(evidence)?;
    Ok(())
}

struct Hit {
    score: f64,
    subject: String,
    row: String,
}

// DIAMOND emits queries in input order. Keep at most six frames' worth of
// hits and apply the same five-subject limit across the whole transcript.
fn flush(hits: &mut Vec<Hit>, out: &mut impl Write) -> Result<()> {
    hits.sort_by(|a, b| b.score.total_cmp(&a.score));
    let mut subjects = HashSet::new();
    for hit in hits.drain(..) {
        if subjects.insert(hit.subject) {
            writeln!(out, "{}", hit.row)?;
            if subjects.len() == 5 {
                break;
            }
        }
    }
    Ok(())
}

fn restore(path: &Path, input: impl BufRead, out: &mut impl Write) -> Result<()> {
    let mut hits = Vec::new();
    let mut last = 0;
    for (line_idx, line) in input.lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        let mut fields: Vec<_> = line.splitn(14, '\t').collect();
        // Frame merging can discard rows before the final evidence is parsed.
        let (_, score) =
            parse_diamond_scores(&fields).with_context(|| diamond_line_context(path, line_idx))?;
        ensure!(fields.len() == 14, "malformed DIAMOND blastp row");
        let mut header = fields[0].splitn(4, ':');
        let mut next = || header.next().context("missing translated query metadata");
        let ordinal = next()?.parse::<usize>()?;
        let len = next()?.parse::<usize>()?;
        let frame = next()?.parse::<i8>()?;
        let id = next()?;
        ensure!(
            ordinal >= last && FRAMES.contains(&frame) && !id.is_empty(),
            "invalid or unordered DIAMOND frame"
        );
        if ordinal != last {
            flush(&mut hits, out)?;
            last = ordinal;
        }
        let offset = usize::from(frame.unsigned_abs()) - 1;
        let start = fields[6].parse::<usize>()?;
        let end = fields[7].parse::<usize>()?;
        ensure!(
            start > 0 && start <= end && end <= len.saturating_sub(offset) / 3,
            "out-of-range DIAMOND protein coordinates"
        );
        // Convert 1-based inclusive amino-acid positions back to the query
        // bases. Reverse hits run from the higher to the lower coordinate.
        let left = offset + 3 * (start - 1);
        let right = offset + 3 * end;
        let qstart = if frame > 0 { left + 1 } else { len - left }.to_string();
        let qend = if frame > 0 { right } else { len - right + 1 }.to_string();
        let strand = frame.to_string();
        fields[0] = id;
        fields[6] = &qstart;
        fields[7] = &qend;
        fields[12] = &strand;
        hits.push(Hit {
            score,
            subject: fields[1].to_string(),
            row: fields.join("\t"),
        });
    }
    flush(&mut hits, out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(header: &str, subject: &str, score: usize) -> String {
        format!("{header}\t{subject}\t100\t3\t0\t0\t2\t4\t3\t5\t1e-8\t{score}\t0\ttitle\n")
    }

    #[test]
    fn all_frames_restore_one_based_nucleotide_coordinates() {
        for (frame, start, end) in [
            (1, 4, 12),
            (2, 5, 13),
            (3, 6, 14),
            (-1, 17, 9),
            (-2, 16, 8),
            (-3, 15, 7),
        ] {
            let mut out = Vec::new();
            restore(
                Path::new("hits.tsv"),
                hit(&format!("1:20:{frame}:tx:one"), "p", 42).as_bytes(),
                &mut out,
            )
            .unwrap();
            let line = String::from_utf8(out).unwrap();
            let h = super::super::parse_diamond_hit(line.trim()).unwrap();
            assert_eq!(h.qseqid, "tx:one");
            assert_eq!((h.qframe, h.qstart, h.qend), (frame, start, end));
        }
        for invalid in ["1:20:0:q", "1:11:1:q", "1:20:7:q", "1:20:1", "q"] {
            let row = hit(invalid, "p", 42);
            assert!(restore(Path::new("hits.tsv"), row.as_bytes(), &mut Vec::new()).is_err());
        }
    }

    #[test]
    fn restore_validates_scores_even_for_discarded_frames() {
        let best = hit("0:20:1:x", "a", 50);
        let duplicate = hit("0:20:-1:x", "a", 45);
        for (column, row) in [
            ("pident", duplicate.replace("\t100\t", "\t101\t")),
            ("bitscore", duplicate.replace("\t45\t", "\t-inf\t")),
        ] {
            let rows = format!("{best}{row}");
            let err = restore(Path::new("hits.tsv"), rows.as_bytes(), &mut Vec::new()).unwrap_err();
            let message = format!("{err:#}");
            assert!(
                message.contains("DIAMOND outfmt6 line 2 from hits.tsv"),
                "{message}"
            );
            assert!(message.contains(column), "{message}");
        }
    }

    #[test]
    fn merge_best_hit_per_subject_and_limit_each_transcript() {
        let mut rows = hit("0:20:1:x", "a", 3) + &hit("0:20:-1:x", "a", 50);
        for (i, name) in ["b", "c", "d", "e", "f"].iter().enumerate() {
            rows += &hit("0:20:-2:x", name, i + 4);
        }
        rows += &hit("1:20:1:y", "a", 1);
        let mut out = Vec::new();
        restore(Path::new("hits.tsv"), rows.as_bytes(), &mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let hits: Vec<_> = text
            .lines()
            .map(|s| super::super::parse_diamond_hit(s).unwrap())
            .collect();
        assert_eq!(
            hits.iter().map(|h| h.sseqid.as_str()).collect::<Vec<_>>(),
            ["a", "f", "e", "d", "c", "a"]
        );
        assert_eq!(hits[0].qframe, -1);
        assert_eq!(hits[5].qseqid, "y");
    }

    #[test]
    fn protein_fallback_applies_the_requested_code_and_preserves_existing_output_on_failure() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("query.fa");
        let out = dir.path().join("result.tsv");
        std::fs::write(&input, ">x:1 title\nATGTGATAATAGNNN\n").unwrap();
        std::fs::write(&out, "previous").unwrap();
        let result = search(&input, &out, GeneticCode::Condylostoma, |fasta, hits| {
            let frames = std::fs::read_to_string(fasta)?;
            assert!(frames.starts_with(">0:15:1:x:1\nMWQQX\n"));
            assert_eq!(frames.matches('>').count(), 6);
            std::fs::write(hits, "invalid")?;
            Ok(())
        });
        assert!(result.is_err());
        assert_eq!(std::fs::read_to_string(&out).unwrap(), "previous");
    }
}
