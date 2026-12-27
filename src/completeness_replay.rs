//! Apply saved group memberships without retaining the catalog's sequences.
use super::{Args, Plan};
use anyhow::{ensure, Context, Result};
use mintx_io::{open_text, output::Output, Record};
use mintx_v3::{
    completeness::{check_memory, Evidence},
    representatives::{Choice, MAP_HEADER},
    MemoryLimit,
};
use sha2::{Digest, Sha256};
use std::{
    collections::HashMap,
    io::{BufRead, Write},
    path::Path,
};

#[derive(Default)]
pub(super) struct Catalog {
    ids: Vec<String>,
    lengths: Vec<usize>,
    digests: Vec<[u8; 32]>,
}

impl Catalog {
    pub fn push(&mut self, record: &Record) {
        self.ids.push(record.id.clone());
        self.lengths.push(record.seq.len());
        self.digests.push(Sha256::digest(&record.seq).into());
    }

    fn groups(&self, path: &Path, memory: MemoryLimit) -> Result<Vec<Choice>> {
        let mut lines = open_text(path)?.lines();
        ensure!(
            lines.next().transpose()?.as_deref() == Some(MAP_HEADER),
            "expected the --representative-map header"
        );
        let index: HashMap<_, _> = self
            .ids
            .iter()
            .enumerate()
            .map(|(i, id)| (id.as_str(), i))
            .collect();
        let lookup = |id: &str| {
            index
                .get(id)
                .copied()
                .with_context(|| format!("unknown ID {id} in representative map"))
        };
        let mut choices: Vec<_> = (0..self.ids.len())
            .map(|_| Choice {
                representative: usize::MAX,
                orf_aa: 0,
            })
            .collect();
        check_memory(memory, "reading representative map")?;
        for line in lines {
            let line = line?;
            let mut fields = line.split('\t');
            let (Some(id), Some(anchor), Some(length), Some(orf)) =
                (fields.next(), fields.next(), fields.next(), fields.next())
            else {
                anyhow::bail!("expected four representative map columns")
            };
            ensure!(
                fields.next().is_none(),
                "expected four representative map columns"
            );
            let i = lookup(id)?;
            ensure!(
                choices[i].representative == usize::MAX,
                "duplicate map entry for {id}"
            );
            ensure!(
                length.parse::<usize>()? == self.lengths[i],
                "map length mismatch for {id}"
            );
            let representative = lookup(anchor)?;
            let orf_aa = orf
                .parse::<usize>()
                .with_context(|| format!("invalid orf_aa in representative map for {id}"))?;
            let max_orf_aa = self.lengths[i] / 3;
            ensure!(
                orf_aa <= max_orf_aa,
                "invalid orf_aa in representative map for {id} ({orf_aa} exceeds {max_orf_aa})"
            );
            choices[i] = Choice {
                representative,
                orf_aa,
            };
        }
        for (i, choice) in choices.iter().enumerate() {
            let rep = choice.representative;
            ensure!(rep != usize::MAX, "missing map entry for {}", self.ids[i]);
            ensure!(
                choices[rep].representative == rep,
                "representative {} must map to itself",
                self.ids[rep]
            );
        }
        Ok(choices)
    }

    pub fn select(
        &self,
        args: &Args,
        evidence: &mut Evidence<'_>,
        plan: &Plan<'_>,
    ) -> Result<(Output, Output)> {
        let mut choices = self.groups(
            args.representative_map.as_deref().unwrap(),
            plan.settings.memory,
        )?;
        if plan.settings.aware {
            evidence.rerank(&self.ids, &mut choices, plan.settings.memory)?;
        }
        let mut map = Output::new(args.representative_map_out.as_deref().unwrap())?;
        writeln!(map, "{MAP_HEADER}")?;
        for (i, choice) in choices.iter().enumerate() {
            let id = &self.ids[i];
            if i == choice.representative && !plan.settings.aware {
                evidence.label(id, true)?;
            }
            writeln!(
                map,
                "{id}\t{}\t{}\t{}",
                self.ids[choice.representative], self.lengths[i], choice.orf_aa
            )?;
        }
        let mut fasta = Output::new(args.representatives_out.as_deref().unwrap())?;
        self.copy_selected(&args.input, &choices, &mut fasta, plan.settings.memory)?;
        Ok((fasta, map))
    }

    // Verify every scored record while copying selected records verbatim.
    fn copy_selected(
        &self,
        input: &Path,
        choices: &[Choice],
        out: &mut Output,
        memory: MemoryLimit,
    ) -> Result<()> {
        let mut reader = open_text(input)?;
        let mut line = String::new();
        let mut count = 0;
        let mut selected = false;
        let mut digest = Sha256::new();
        let mut bases = Vec::new();
        loop {
            line.clear();
            let eof = reader.read_line(&mut line)? == 0;
            if eof || line.starts_with('>') {
                if count > 0 {
                    let hash: [u8; 32] = digest.finalize_reset().into();
                    ensure!(
                        hash == self.digests[count - 1],
                        "FASTA sequence changed during replay for {}",
                        self.ids[count - 1]
                    );
                }
                if eof {
                    break;
                }
                let id = line[1..]
                    .split_whitespace()
                    .next()
                    .context("missing FASTA ID")?;
                ensure!(
                    self.ids.get(count).is_some_and(|expected| expected == id),
                    "FASTA ID changed during replay"
                );
                selected = choices[count].representative == count;
                count += 1;
                if count.is_multiple_of(1024) {
                    check_memory(memory, "copying representatives")?;
                }
            } else if count > 0 {
                bases.clear();
                bases.extend_from_slice(line.trim().as_bytes());
                mintx_io::normalize_sequence(&mut bases);
                digest.update(&bases);
            }
            if selected {
                out.write_all(line.as_bytes())?;
            }
        }
        ensure!(count == self.ids.len(), "FASTA truncated during replay");
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn catalog() -> Catalog {
        let mut catalog = Catalog::default();
        for (id, seq) in [
            ("a", "ACTGTA"),
            ("member", "TTACG"),
            ("b", "GGT"),
            ("end", "TT"),
        ] {
            catalog.push(&Record {
                id: id.into(),
                seq: seq.as_bytes().to_vec(),
                qual: None,
            });
        }
        catalog
    }

    #[test]
    fn replay_checks_all_sequences_and_copies_selected_bytes() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let input = dir.path().join("input.fa");
        let output = dir.path().join("selected.fa");
        let catalog = catalog();
        let choices = [0, 0, 2, 2].map(|representative| Choice {
            representative,
            orf_aa: 0,
        });
        let replay = |text: &str| {
            fs::write(&input, text)?;
            mintx_io::output::atomic(&output, |out| {
                catalog.copy_selected(&input, &choices, out, MemoryLimit::default())
            })
        };

        let first = ">a description\r\n aCU \r\ngTa\r\n";
        let second = ">b\tmore text\ngGu\n";
        let text = format!(" \t\r\n{first}>member\nuUa\n cG \n{second}>end\nuT");
        replay(&text)?;
        assert_eq!(fs::read_to_string(&output)?, format!("{first}{second}"));

        fs::write(&output, "previous")?;
        for changed in [
            text.replace("uUa", "uCa"),
            text.trim_end_matches('T').to_owned(),
            text.replace("gGu", "gAu"),
        ] {
            let err = replay(&changed).unwrap_err();
            assert!(err.to_string().contains("FASTA sequence changed"), "{err}");
            assert_eq!(fs::read_to_string(&output)?, "previous");
        }
        Ok(())
    }

    #[test]
    fn map_bounds_orf_aa_by_each_transcript_length() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("groups.tsv");
        let catalog = catalog();
        let read = |orf: &str| {
            let rows = format!("member\ta\t5\t{orf}\na\ta\t6\t2\nb\tb\t3\t0\nend\tb\t2\t0\n");
            fs::write(&path, format!("{MAP_HEADER}\n{rows}"))?;
            catalog.groups(&path, MemoryLimit::default())
        };
        let choices = read("1")?;
        assert_eq!(
            choices.iter().map(|c| c.orf_aa).collect::<Vec<_>>(),
            [2, 1, 0, 0]
        );
        for orf in ["2", &usize::MAX.to_string(), "x"] {
            let err = read(orf).err().expect("invalid orf_aa").to_string();
            assert!(err.contains("orf_aa") && err.contains("member"), "{err}");
        }
        Ok(())
    }
}
