//! One ordered producer and independent exact-count tables. A table has one
//! owner for the entire pass. Interleave hot and cold tables across workers
//! and bound the amount of data in flight, irrespective of input depth.
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};

use anyhow::Result;

const QUEUE_DEPTH: usize = 4;

pub(crate) trait Table: Default + Send {
    type Key: Send;
    const BATCH: usize;
    fn insert(&mut self, key: Self::Key);

    fn insert_batch(&mut self, keys: impl Iterator<Item = Self::Key>) {
        for key in keys {
            self.insert(key);
        }
    }

    // Budgeted counters always insert directly, including after a spill.
    // Let tables keep their original allocation policy on this path.
    fn insert_bounded(&mut self, key: Self::Key) {
        self.insert(key);
    }
}

pub(crate) struct Counter<T: Table> {
    tables: Vec<T>,
    pending: Vec<Vec<T::Key>>,
    direct: bool,
    routes: Vec<Route<T::Key>>,
}

// One allocation per flush can leave many more pages resident than the
// bounded queue holds, particularly when freed by a different thread.
struct Route<K> {
    jobs: SyncSender<(usize, Vec<K>)>,
    spare: Receiver<Vec<K>>,
}

impl<T: Table> Counter<T> {
    const LOCAL_STRIDE: usize = 4;

    pub fn empty(n: usize) -> Self {
        Self {
            tables: (0..n).map(|_| T::default()).collect(),
            pending: (0..n).map(|_| Vec::new()).collect(),
            direct: false,
            routes: Vec::new(),
        }
    }

    pub fn bounded(mut self, memory: crate::MemoryLimit) -> Self {
        self.direct = memory.bytes().is_some();
        self
    }

    #[inline]
    pub fn push(&mut self, i: usize, key: T::Key) {
        if self.direct {
            self.tables[i].insert_bounded(key);
            return;
        }
        let batch = &mut self.pending[i];
        batch.push(key);
        if batch.len() == T::BATCH {
            self.flush(i);
        }
    }

    #[inline(never)]
    fn flush(&mut self, i: usize) {
        let batch = &mut self.pending[i];
        let local = self.routes.len() == 1 && i.is_multiple_of(Self::LOCAL_STRIDE);
        if self.routes.is_empty() || local {
            let table = &mut self.tables[if local { i / Self::LOCAL_STRIDE } else { i }];
            table.insert_batch(batch.drain(..));
        } else {
            let route = &self.routes[i % self.routes.len()];
            let spare = route
                .spare
                .try_recv()
                .unwrap_or_else(|_| Vec::with_capacity(T::BATCH));
            let keys = std::mem::replace(batch, spare);
            route
                .jobs
                .send((i / self.routes.len(), keys))
                .expect("counter disconnected");
        }
    }

    pub fn populate(
        mut self,
        workers: usize,
        fill: impl FnOnce(&mut Self) -> Result<()>,
    ) -> Result<Self> {
        let workers = if self.direct {
            0
        } else {
            workers.min(self.tables.len())
        };
        if workers == 0 {
            fill(&mut self)?;
            return Ok(self);
        }
        let mut tables = std::mem::take(&mut self.tables);
        // With a single consumer the producer spends much of the spectrum
        // pass blocked on its queue. Keep one table in four on the producer,
        // which also decodes the reads and distributes all keys. Retain the
        // original lane indices and restore the tables before the final flush.
        if workers == 1 {
            self.tables = tables
                .iter_mut()
                .step_by(Self::LOCAL_STRIDE)
                .map(std::mem::take)
                .collect();
        }
        let mut counter = std::thread::scope(|scope| {
            let mut producer = self;
            let mut lanes: Vec<Vec<&mut T>> = (0..workers).map(|_| Vec::new()).collect();

            for (i, table) in tables.iter_mut().enumerate() {
                lanes[i % workers].push(table);
            }
            for mut lane in lanes {
                let (jobs, rx) = sync_channel(QUEUE_DEPTH);
                // Allow for the queue, the worker and the producer swapping
                // out a full batch. Neither side waits for an empty buffer.
                let (give_back, spare) = sync_channel(QUEUE_DEPTH + 2);
                producer.routes.push(Route { jobs, spare });
                std::thread::Builder::new().spawn_scoped(scope, move || {
                    for (i, mut keys) in rx {
                        let table = &mut lane[i];
                        table.insert_batch(keys.drain(..));
                        let _ = give_back.try_send(keys);
                    }
                })?;
            }
            fill(&mut producer)?;
            producer.routes.clear();
            Ok::<_, anyhow::Error>(producer)
        })?;
        for (dest, table) in tables
            .iter_mut()
            .step_by(Self::LOCAL_STRIDE)
            .zip(counter.tables)
        {
            *dest = table;
        }
        counter.tables = tables;
        Ok(counter)
    }

    pub fn tables(&self) -> &[T] {
        &self.tables
    }

    // Budgeted producers own the tables directly so they can drain a
    // complete prefix at a checkpoint without racing a counting worker.
    pub fn drain(&mut self) -> impl Iterator<Item = T> + '_ {
        assert!(self.routes.is_empty());
        self.tables
            .iter_mut()
            .zip(&mut self.pending)
            .map(|(table, pending)| {
                let mut t = std::mem::take(table);
                for key in std::mem::take(pending) {
                    t.insert(key);
                }
                t
            })
    }

    pub fn into_tables(self) -> Vec<T> {
        let mut tables = self.tables;
        for (t, keys) in tables.iter_mut().zip(self.pending) {
            for k in keys {
                t.insert(k);
            }
        }
        tables
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Default)]
    struct Trace(Vec<usize>);

    impl Table for Trace {
        type Key = usize;
        const BATCH: usize = 7;
        fn insert(&mut self, k: usize) {
            self.0.push(k);
        }
    }

    #[test]
    fn worker_returns_drained_storage_to_the_next_flush() {
        let tables = Counter::<Trace>::empty(2)
            .populate(1, |c| {
                // Send enough work to force the worker past the first batch,
                // without depending on its speed or waiting for a spare.
                let first: Vec<usize> = (0..Trace::BATCH).collect();
                let ptr = first.as_ptr();
                let jobs = &c.routes[0].jobs;
                jobs.send((1, first)).unwrap();
                for _ in 0..=QUEUE_DEPTH {
                    jobs.send((1, Vec::new())).unwrap();
                }
                for i in Trace::BATCH..2 * Trace::BATCH {
                    c.push(1, i);
                }
                assert!(c.pending[1].is_empty());
                assert_eq!(c.pending[1].as_ptr(), ptr);
                Ok(())
            })
            .unwrap()
            .into_tables();
        assert!(tables[1].0.iter().copied().eq(0..2 * Trace::BATCH));
    }

    #[test]
    fn interleaved_tables_keep_order_and_flush_partial_batches() {
        for workers in [0, 1, 3, 7, 16] {
            let tables = Counter::<Trace>::empty(11)
                .populate(workers, |c| {
                    for i in 0..10013 {
                        c.push(i % 11, i);
                    }
                    Ok(())
                })
                .unwrap()
                .into_tables();
            for (i, t) in tables.iter().enumerate() {
                assert!(t.0.iter().copied().eq((i..10013).step_by(11)));
            }
        }
    }

    #[test]
    fn local_and_queued_tables_keep_pending_keys_across_passes() {
        let mut counter = Counter::<Trace>::empty(9);
        for workers in [1, 3, 1, 0] {
            counter = counter
                .populate(workers, |c| {
                    for i in 0..55 {
                        for j in [0, 1, 4, 7, 8] {
                            c.push(j, workers * 100 + i);
                        }
                    }
                    Ok(())
                })
                .unwrap();
        }
        for (j, t) in counter.into_tables().into_iter().enumerate() {
            if [0, 1, 4, 7, 8].contains(&j) {
                assert!(t
                    .0
                    .into_iter()
                    .eq([1, 3, 1, 0].into_iter().flat_map(|w| w * 100..w * 100 + 55)));
            } else {
                assert!(t.0.is_empty());
            }
        }
    }

    #[test]
    fn failing_producer_closes_every_lane() {
        let error = Counter::<Trace>::empty(9)
            .populate(3, |c| {
                for i in 0..1024 {
                    c.push(0, i);
                }
                anyhow::bail!("bad input")
            })
            .err()
            .unwrap();
        assert_eq!(error.to_string(), "bad input");
    }
}
