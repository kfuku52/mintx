use std::fs::{create_dir_all, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use tempfile::NamedTempFile;

use crate::compact::Compact;
use crate::graph::Handle;
use crate::paths::{key, Assembly};
use crate::representatives::Choice;
use crate::{Config, RepresentativeOutput, Stats};

pub(crate) fn atomic(
    path: &Path,
    emit: impl FnOnce(&mut BufWriter<&mut File>) -> Result<()>,
) -> Result<()> {
    let mut temp = temporary(path)?;
    {
        let mut writer = BufWriter::new(temp.as_file_mut());
        emit(&mut writer)?;
        writer.flush()?;
    }
    temp.persist(path)
        .with_context(|| format!("publishing {}", path.display()))?;
    Ok(())
}

pub(crate) fn temporary(path: &Path) -> Result<NamedTempFile> {
    let dir = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    create_dir_all(dir).with_context(|| format!("creating {}", dir.display()))?;
    Ok(NamedTempFile::new_in(dir)?)
}

fn sign(id: Handle) -> char {
    if id.strand() == 0 {
        '+'
    } else {
        '-'
    }
}

fn gfa(out: &mut impl Write, g: &Compact, assembly: &Assembly) -> Result<()> {
    writeln!(out, "H\tVN:Z:1.0")?;
    for (i, seg) in g.segments.iter().enumerate() {
        write!(out, "S\tu{}\t", i + 1)?;
        out.write_all(&seg.sequence)?;
        writeln!(out, "\tKC:i:{}", seg.mass)?;
    }
    for i in 0..g.segments.len() {
        let id = Handle::new(i);
        for a in [id, id.rev()] {
            let mut link = |b: Handle, n: usize| -> Result<()> {
                if key(a, b) == (a, b) {
                    writeln!(
                        out,
                        "L\tu{}\t{}\tu{}\t{}\t{}M",
                        a.index() + 1,
                        sign(a),
                        b.index() + 1,
                        sign(b),
                        n
                    )?;
                }
                Ok(())
            };
            for &b in g.outgoing(g.end(a)) {
                link(b, g.k)?;
            }
            if let Some(bridge) = assembly.bridges.next(a) {
                link(bridge.next, bridge.overlap)?;
            }
        }
    }
    for (i, tx) in assembly.transcripts.iter().enumerate() {
        write!(out, "P\ttx{}\t", i + 1)?;
        for (j, &id) in tx.path.iter().enumerate() {
            if j > 0 {
                write!(out, ",")?;
            }
            write!(out, "u{}{}", id.index() + 1, sign(id))?;
        }
        write!(out, "\t")?;
        if tx.path.len() == 1 {
            write!(out, "*")?;
        }
        for (j, edges) in tx.path.windows(2).enumerate() {
            if j > 0 {
                write!(out, ",")?;
            }
            let n = assembly
                .bridges
                .next(edges[0])
                .map_or(g.k, |bridge| bridge.overlap);
            write!(out, "{n}M")?;
        }
        writeln!(out)?;
    }
    Ok(())
}

pub(crate) fn fasta_record(
    out: &mut impl Write,
    id: impl std::fmt::Display,
    seq: &[u8],
) -> Result<()> {
    writeln!(out, ">{id} len={}", seq.len())?;
    for chunk in seq.chunks(80) {
        out.write_all(chunk)?;
        writeln!(out)?;
    }
    Ok(())
}

pub(crate) fn publish(
    cfg: &Config,
    stats: &Stats,
    g: &Compact,
    assembly: &Assembly,
    selection: Option<(&RepresentativeOutput, Vec<Choice>)>,
) -> Result<()> {
    if let Some(path) = &cfg.gfa {
        atomic(path, |out| gfa(out, g, assembly))?;
    }
    if let Some(path) = &cfg.confidence {
        atomic(path, |out| {
            writeln!(
                out,
                "transcript\tlength\tsegments\tfragment_bridges\tmean_depth"
            )?;
            for (i, t) in assembly.transcripts.iter().enumerate() {
                let depth = t.mass as f64 / (t.sequence.len() - g.k) as f64;
                writeln!(
                    out,
                    "tx{}\t{}\t{}\t{}\t{:.6}",
                    i + 1,
                    t.sequence.len(),
                    t.path.len(),
                    t.bridges,
                    depth
                )?;
            }
            Ok(())
        })?;
    }
    if let Some((paths, choices)) = selection {
        if let Some(map) = &paths.map {
            atomic(map, |out| {
                writeln!(out, "transcript\trepresentative\tlength\torf_aa")?;
                for (i, c) in choices.iter().enumerate() {
                    writeln!(
                        out,
                        "tx{}\ttx{}\t{}\t{}",
                        i + 1,
                        c.representative + 1,
                        assembly.transcripts[i].sequence.len(),
                        c.orf_aa
                    )?;
                }
                Ok(())
            })?;
        }
        atomic(&paths.fasta, |out| {
            for (i, c) in choices.iter().enumerate() {
                if i == c.representative {
                    fasta_record(
                        out,
                        format_args!("tx{}", i + 1),
                        &assembly.transcripts[i].sequence,
                    )?;
                }
            }
            Ok(())
        })?;
    }
    if let Some(path) = &cfg.report {
        atomic(path, |out| stats.report(out, cfg))?;
    }
    atomic(&cfg.output, |out| {
        for (i, t) in assembly.transcripts.iter().enumerate() {
            fasta_record(out, format_args!("tx{}", i + 1), &t.sequence)?;
        }
        Ok(())
    })
}
