//! Exact multinomial resampling in class space. An integer alias table
//! gives constant time per draw without expanding fragment multiplicities.
use super::{atomic, tpm_rates, Bootstrap, Classes, MemoryLimit, Random};
use anyhow::Result;
use std::io::Write;

struct Sampler {
    total: u64,
    columns: Vec<(u64, usize)>,
}

impl Sampler {
    fn new(classes: &Classes, memory: MemoryLimit) -> Result<Self> {
        let total = classes.multiplicities().sum::<u64>();
        let size = classes.multiplicities().count();
        let mut columns = vec![(total, 0); size];
        let mut small = Vec::new();
        let mut large = Vec::new();
        for (i, n) in classes.multiplicities().enumerate() {
            if i % 16384 == 0 {
                memory.check("bootstrap sampler")?;
            }
            let mass = u128::from(n) * size as u128;
            if mass < u128::from(total) {
                small.push((i, mass));
            } else {
                large.push((i, mass));
            }
        }
        memory.check("bootstrap sampler")?;
        // Each column holds exactly 'total' tickets. Fill a light column
        // from a heavy one and reclassify the donor's remaining tickets.
        while let Some((i, mass)) = small.pop() {
            let (j, donor) = large.pop().unwrap();
            columns[i] = (mass as u64, j);
            let rest = donor - (u128::from(total) - mass);
            if rest < u128::from(total) {
                small.push((j, rest));
            } else {
                large.push((j, rest));
            }
        }
        Ok(Self { total, columns })
    }

    fn draw(&self, rng: &mut Random, counts: &mut [u64]) {
        counts.fill(0);
        if counts.len() == 1 {
            counts[0] = self.total;
            return;
        }
        for _ in 0..self.total {
            let i = rng.below(counts.len() as u64) as usize;
            let (cut, other) = self.columns[i];
            counts[if rng.below(self.total) < cut {
                i
            } else {
                other
            }] += 1;
        }
    }
}

pub(super) fn write(
    request: Bootstrap<'_>,
    classes: &Classes,
    ids: &[String],
    effective: &[f64],
    memory: MemoryLimit,
) -> Result<()> {
    if let Some(warning) = write_draws(request, classes, ids, effective, memory, Classes::fit)? {
        eprintln!("{warning}");
    }
    Ok(())
}

fn write_draws(
    request: Bootstrap<'_>,
    classes: &Classes,
    ids: &[String],
    effective: &[f64],
    memory: MemoryLimit,
    fit: impl Fn(Classes, &[f64]) -> crate::abundance::Estimate,
) -> Result<Option<String>> {
    let mut rng = Random(request.seed);
    let sampler = Sampler::new(classes, memory)?;
    let mut counts = vec![0; sampler.columns.len()];
    memory.check("bootstrap sampler")?;
    let mut unconverged = 0;
    atomic(request.out, |out| {
        writeln!(out, "Replicate\tName\tNumReads\tTPM")?;
        for rep in 1..=request.replicates.get() {
            sampler.draw(&mut rng, &mut counts);
            let sample = classes.resampled(&counts);
            memory.check("bootstrap resampling")?;
            let fit = fit(sample, effective);
            unconverged += usize::from(!fit.converged);
            memory.check("bootstrap fit")?;
            let tpm = tpm_rates(&fit.counts, effective);
            for (i, name) in ids.iter().enumerate() {
                writeln!(out, "{rep}\t{name}\t{:.6}\t{:.6}", fit.counts[i], tpm(i))?;
            }
        }
        Ok(())
    })?;
    Ok((unconverged != 0).then(|| {
        format!(
            "warning: bootstrap EM reached its iteration limit before convergence in {unconverged} of {} replicates",
            request.replicates
        )
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn capped_draws_produce_one_counted_warning_and_keep_every_row() {
        let tmp = tempfile::tempdir().unwrap();
        let path = tmp.path().join("draws.tsv");
        let mut classes = Classes::new(2);
        classes.add(&[0], 1);
        classes.add(&[0, 1], 1);
        // Of 20 seed-zero draws, 12 contain one fragment of each kind.
        // Only these mixed draws need more than two ordinary steps.
        let warning = write_draws(
            Bootstrap {
                replicates: 20.try_into().unwrap(),
                out: &path,
                seed: 0,
            },
            &classes,
            &["a".into(), "b".into()],
            &[1.; 2],
            MemoryLimit::default(),
            |sample, lengths| sample.fit_with_limit(lengths, 2),
        )
        .unwrap();
        assert_eq!(
            warning.as_deref(),
            Some("warning: bootstrap EM reached its iteration limit before convergence in 12 of 20 replicates")
        );
        assert_eq!(std::fs::read_to_string(path).unwrap().lines().count(), 41);
    }

    #[test]
    fn resampling_refits_weighted_and_unweighted_classes_without_expansion() {
        let mut classes = Classes::new(4);
        classes.add(&[1], 4);
        classes.add(&[0, 1], 12);
        classes.add_weighted(vec![(0, 1.0), (2, 3.0)], 8);
        let mut rng = Random(u64::MAX);
        let sampler = Sampler::new(&classes, MemoryLimit::default()).unwrap();
        let mut totals = [0; 3];
        for _ in 0..2000 {
            let mut draws = [0; 3];
            sampler.draw(&mut rng, &mut draws);
            for (t, n) in totals.iter_mut().zip(draws) {
                *t += n;
            }
            assert_eq!(draws.iter().sum::<u64>(), 24);
        }
        for (t, mean) in totals.into_iter().zip([8000i64, 24000, 16000]) {
            assert!(t.abs_diff(mean as u64) < 400);
        }
        let fit = classes.resampled(&[0, 0, 24]).fit(&[100.; 4]);
        assert!(fit.counts[2] > 23.999);
        assert_eq!(fit.ambiguous, [24, 0, 24, 0]);
        assert_eq!(
            classes.resampled(&[0, 24, 0]).fit(&[100.; 4]).counts,
            [12., 12., 0., 0.]
        );
    }
}
