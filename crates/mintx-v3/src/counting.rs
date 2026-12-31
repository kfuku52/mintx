//! One ordered producer and independent exact-count tables. A table has one
//! owner for the entire pass. Interleave hot and cold tables across workers
//! and bound the amount of data in flight, irrespective of input depth.
use std::sync::mpsc::{sync_channel, Receiver, SyncSender};

use anyhow::Result;

const QUEUE_DEPTH: usize = 4;

/// Reinsert a distinct key into a power-of-two table with free space.
/// Select the first candidate before the loop so only longer collisions
/// need a loop iteration. New observations must still check the full key.
#[inline]
pub(crate) fn vacant_slot<T: PartialEq>(slots: &[T], home: usize, empty: T) -> usize {
    let mask = slots.len() - 1;
    let mut i = if slots[home] == empty {
        home
    } else {
        (home + 1) & mask
    };
    while slots[i] != empty {
        i = (i + 1) & mask;
    }
    i
}

pub(crate) trait Table: Default + Send {
    type Key: Send;
    const BATCH: usize;
    fn insert(&mut self, key: Self::Key);

    fn insert_batch(&mut self, keys: std::vec::Drain<'_, Self::Key>) {
        for key in keys {
            self.insert(key);
        }
    }

    // Budgeted counters can use a different load limit.
    fn insert_bounded(&mut self, key: Self::Key) {
        self.insert(key);
    }

    fn insert_bounded_batch(&mut self, keys: std::vec::Drain<'_, Self::Key>) {
        for key in keys {
            self.insert_bounded(key);
        }
    }
}

pub(crate) struct Counter<T: Table> {
    tables: Vec<T>,
    pending: Vec<Vec<T::Key>>,
    // A bounded counter has no workers. A batch of one bypasses pending.
    local_batch: Option<usize>,
    routes: Vec<Route<T::Key>>,
}

// Send several small flushes in one message. Each lane keeps one job
// under construction. A returned job supplies both it and its key buffers.
type Job<K> = Vec<(usize, Vec<K>)>;

struct Route<K> {
    jobs: SyncSender<Job<K>>,
    spare: Receiver<Job<K>>,
    filling: Job<K>,
    used: usize,
}

impl<K> Route<K> {
    fn push(&mut self, table: usize, batch: &mut Vec<K>, size: usize) {
        if self.filling.is_empty() {
            self.filling = self.spare.try_recv().unwrap_or_else(|_| {
                // Four 4 KiB link batches or one 16 KiB spectrum batch.
                let group = (16384 / size / size_of::<K>().max(1)).clamp(1, 4);
                (0..group).map(|_| (0, Vec::with_capacity(size))).collect()
            });
        }
        let (index, keys) = &mut self.filling[self.used];
        *index = table;
        std::mem::swap(batch, keys);
        self.used += 1;
        if self.used == self.filling.len() {
            self.send();
        }
    }

    fn send(&mut self) {
        if self.used != 0 {
            self.filling.truncate(self.used);
            self.jobs
                .send(std::mem::take(&mut self.filling))
                .expect("counter disconnected");
            self.used = 0;
        }
    }
}

impl<T: Table> Counter<T> {
    const LOCAL_STRIDE: usize = 4;

    pub fn empty(n: usize) -> Self {
        Self {
            tables: (0..n).map(|_| T::default()).collect(),
            pending: (0..n).map(|_| Vec::new()).collect(),
            local_batch: None,
            routes: Vec::new(),
        }
    }

    pub fn bounded(self, memory: crate::MemoryLimit) -> Self {
        self.bounded_batch(memory, 1)
    }

    pub fn bounded_batch(mut self, memory: crate::MemoryLimit, size: usize) -> Self {
        assert!(size != 0);
        self.local_batch = memory.bytes().map(|_| size);
        self
    }

    #[inline]
    pub fn push(&mut self, i: usize, key: T::Key) {
        if let Some(size) = self.local_batch {
            if size == 1 {
                self.tables[i].insert_bounded(key);
            } else {
                let batch = &mut self.pending[i];
                batch.push(key);
                if batch.len() == size {
                    self.tables[i].insert_bounded_batch(batch.drain(..));
                }
            }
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
            let workers = self.routes.len();
            self.routes[Self::owner(i, workers)].push(i / workers, batch, T::BATCH);
        }
    }

    // Keep a run for one table together when it fits in the current
    // batch. Crossing a flush or writing directly uses normal insertion
    // so both routes see the same batch boundaries and key order.
    #[inline]
    pub fn extend(&mut self, i: usize, keys: impl ExactSizeIterator<Item = T::Key>) {
        if self.local_batch.is_some() || keys.len() > T::BATCH - self.pending[i].len() {
            for key in keys {
                self.push(i, key);
            }
            return;
        }
        let batch = &mut self.pending[i];
        batch.extend(keys);
        if batch.len() == T::BATCH {
            self.flush(i);
        }
    }

    // Rotate each row so that periodic prefixes don't all hit one
    // lane. Each full row still places one table on each worker.
    fn owner(i: usize, workers: usize) -> usize {
        (i + i / workers) % workers
    }

    pub fn populate(
        mut self,
        workers: usize,
        fill: impl FnOnce(&mut Self) -> Result<()>,
    ) -> Result<Self> {
        let workers = if self.local_batch.is_some() {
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
                lanes[Self::owner(i, workers)].push(table);
            }
            for mut lane in lanes {
                let (jobs, rx) = sync_channel(QUEUE_DEPTH);
                // Allow for the queue, the worker and the producer swapping
                // out a full batch. Neither side waits for an empty buffer.
                let (give_back, spare) = sync_channel(QUEUE_DEPTH + 2);
                producer.routes.push(Route {
                    jobs,
                    spare,
                    filling: Vec::new(),
                    used: 0,
                });
                std::thread::Builder::new().spawn_scoped(scope, move || {
                    for mut job in rx {
                        for (i, keys) in &mut job {
                            lane[*i].insert_batch(keys.drain(..));
                        }
                        let _ = give_back.try_send(job);
                    }
                })?;
            }
            fill(&mut producer)?;
            for route in &mut producer.routes {
                route.send();
            }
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

    // With no workers, a checkpoint can finish partial batches in place.
    // Reuse the buffers for subsequent keys in the same table.
    pub fn flush_local(&mut self) {
        assert!(self.routes.is_empty());
        if self.local_batch == Some(1) {
            return;
        }
        for (table, keys) in self.tables.iter_mut().zip(&mut self.pending) {
            if keys.is_empty() {
                continue;
            }
            if self.local_batch.is_some() {
                table.insert_bounded_batch(keys.drain(..));
            } else {
                table.insert_batch(keys.drain(..));
            }
        }
    }

    // Budgeted producers own the tables directly so they can drain a
    // complete prefix at a checkpoint without racing a counting worker.
    pub fn drain(&mut self) -> impl Iterator<Item = T> + '_ {
        self.flush_local();
        self.tables.iter_mut().map(std::mem::take)
    }

    pub fn into_tables(mut self) -> Vec<T> {
        self.flush_local();
        self.tables
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rehash_finds_the_first_hole_including_wrapped_clusters() {
        for pattern in 0..u8::MAX {
            let slots = std::array::from_fn::<_, 8, _>(|i| u32::from(pattern & (1 << i) != 0));
            for home in 0..slots.len() {
                let expected = (home..slots.len())
                    .chain(0..home)
                    .find(|&i| slots[i] == 0)
                    .unwrap();
                assert_eq!(vacant_slot(&slots, home, 0), expected);
                assert_eq!(vacant_slot(&slots.map(|x| !x), home, u32::MAX), expected);
            }
        }
    }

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
    fn single_table_runs_preserve_order_at_and_across_flushes() {
        for direct in [false, true] {
            for workers in [0, 1, 3] {
                let mut counter = Counter::<Trace>::empty(5);
                counter.local_batch = direct.then_some(1);
                let tables = counter
                    .populate(workers, |c| {
                        for i in 0..5 {
                            c.push(i, 0);
                            c.extend(i, 1..7);
                            c.extend(i, 7..7);
                            c.extend(i, 7..12);
                            c.extend(i, 12..16);
                            c.extend(i, 16..60);
                            c.push(i, 60);
                            if direct {
                                assert_eq!(c.tables[i].0.len(), 61);
                                assert!(c.pending[i].is_empty());
                            }
                        }
                        Ok(())
                    })
                    .unwrap()
                    .into_tables();
                for t in tables {
                    assert!(t.0.into_iter().eq(0..61));
                }
            }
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
                jobs.send(vec![(1, first)]).unwrap();
                for _ in 0..=QUEUE_DEPTH {
                    jobs.send(vec![(1, Vec::new())]).unwrap();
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
    fn skewed_lane_drains_every_job_and_key_remainder() {
        for workers in [1, 2, 4, 8] {
            for extra in 0..4 * Trace::BATCH {
                let n = (QUEUE_DEPTH + 2) * 4 * Trace::BATCH + extra;
                let tables = Counter::<Trace>::empty(9)
                    .populate(workers, |counter| {
                        for i in 0..n {
                            counter.push(1, i);
                        }
                        Ok(())
                    })
                    .unwrap()
                    .into_tables();
                assert!(tables[1].0.iter().copied().eq(0..n));
                assert_eq!(tables.iter().map(|t| t.0.len()).sum::<usize>(), n);
            }
        }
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
