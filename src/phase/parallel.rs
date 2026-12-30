//! The caller decodes, checks and reduces in order. Only independent
//! placements run on workers. Each worker owns at most one full block.
use super::{Batch, Cache, Decisions, Mapper, PhaseSurvey, Placement, Replay, Sample, BLOCK};
use anyhow::{anyhow, Context, Result};
use ring::digest::Digest;
use std::{
    collections::VecDeque,
    mem,
    sync::mpsc::{sync_channel, Receiver, SyncSender},
    thread,
};

pub(super) fn workers(threads: usize) -> usize {
    // Bound the number of resident blocks even for very large requests.
    // One slot always belongs to the reader and ordered reduction.
    threads
        .min(thread::available_parallelism().map_or(1, usize::from))
        .min(8)
        .saturating_sub(1)
}

#[derive(Default)]
struct Job {
    batch: Batch,
    decisions: Decisions,
}

struct Worker {
    submit: SyncSender<Job>,
    done: Receiver<Job>,
}

impl Replay<'_> {
    fn worker<'s>(&'s self, scope: &'s thread::Scope<'s, '_>) -> Result<Worker> {
        let (submit, input) = sync_channel::<Job>(1);
        let (output, done) = sync_channel(1);
        thread::Builder::new()
            .spawn_scoped(scope, move || {
                let mut mapper = Mapper::default();
                while let Ok(mut job) = input.recv() {
                    let decisions = &mut job.decisions;
                    decisions.counts.clear();
                    decisions.hits.clear();
                    for f in &job.batch.reads {
                        decisions.record(self, &mut mapper, f, |_, _| {});
                    }
                    if output.send(job).is_err() {
                        break; // The caller stopped, e.g. on a read error.
                    }
                }
            })
            .context("starting --phased-out placement worker")?;
        Ok(Worker { submit, done })
    }

    pub(super) fn parallel(
        &self,
        survey: Option<&mut PhaseSurvey>,
        cache: &mut Cache,
        mut observe: impl FnMut(usize, Placement<'_>),
        workers: usize,
    ) -> Result<Sample> {
        thread::scope(|scope| {
            let mut pending = VecDeque::new();
            let mut job = Job::default();
            let mut mapper = Mapper::default();
            let mut placed = 0;
            let mut collect = |(worker, digest): (Worker, Digest)| -> Result<_> {
                let mut ready = worker
                    .done
                    .recv()
                    .context("awaiting --phased-out placements")?;
                placed += ready.decisions.apply(
                    self.records,
                    &ready.batch.reads,
                    &mut mapper,
                    &mut observe,
                )?;
                if cache.remaining > 0 {
                    cache.store(digest, &ready.decisions);
                }
                ready.batch.used = 0;
                Ok((worker, ready))
            };
            let mut sample = self.read(survey, |f, hash| {
                job.batch.push(f);
                if job.batch.used == BLOCK {
                    let (worker, spare) = if pending.len() == workers {
                        collect(pending.pop_front().unwrap())?
                    } else {
                        (self.worker(scope)?, Job::default())
                    };
                    worker
                        .submit
                        .send(mem::replace(&mut job, spare))
                        .map_err(|_| anyhow!("--phased-out placement worker stopped"))?;
                    pending.push_back((worker, hash.clone().finish()));
                }
                Ok(())
            })?;
            for item in pending {
                collect(item)?;
            }
            // Don't dispatch or cache an incomplete final block.
            for f in &job.batch.reads[..job.batch.used] {
                let n = mapper.visit(self.index, self.records, f, &mut observe);
                placed += usize::from(n > 0);
            }
            sample.placed = placed;
            Ok(sample)
        })
    }
}
