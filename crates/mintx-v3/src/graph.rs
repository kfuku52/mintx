//! The two orientations of a vertex share one exact syncmer key. Each edge
//! records an observed transition and its reverse, never a hypothetical
//! adjacency obtained by enumerating possible next bases.
mod fragments;
mod index;
mod prepare;

pub(crate) use fragments::Fragments;
use index::Index;
pub(crate) use prepare::Prepared;

use crate::{scratch::Array, MemoryLimit};
use anyhow::{ensure, Result};

/// Consecutive closed syncmers in unambiguous sequence are at most k - s
/// bases apart. Set s = k - 8 so either endpoint contains all new bases.
pub(crate) const STEP: usize = 8;
// Two low bits identify read position within the fragment and orientation.
// Larger offsets share the top code and cannot establish repeated starts.
const SATURATED_OFFSET: u16 = u16::MAX >> 2;
// At most one row per edge. A local index fits alongside gap and origin
// without widening Link, even when every edge in the block is at a fork.
const LINKS_PER_BLOCK: usize = 128;
const NO_ROW: u8 = u8::MAX;

// Overlap dependent loads in the resident writer. The distance counts
// entries in the current pass (seeds, keys or links).
const PREFETCH_AHEAD: usize = 32;
pub(crate) const HAS_PREFETCH: bool = cfg!(any(target_arch = "aarch64", target_arch = "x86_64"));

// Missing edges and mismatched tags can give out-of-range indices. Only
// hint at live elements and never keep an address across a resize.
#[inline]
pub(crate) fn prefetch<T>(items: &[T], index: usize) {
    let Some(value) = items.get(index) else {
        return;
    };
    #[cfg(target_arch = "aarch64")]
    // SAFETY: PRFM only hints at a live address. It changes no registers,
    // flags, stack or memory. The AArch64 intrinsic is still unstable.
    unsafe {
        std::arch::asm!(
            "prfm pldl1keep, [{addr}]",
            addr = in(reg) value,
            options(readonly, nostack, preserves_flags)
        );
    }
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::{_mm_prefetch, _MM_HINT_T0};
        // SAFETY: SSE is part of x86-64 and the reference is live.
        unsafe { _mm_prefetch(std::ptr::from_ref(value).cast(), _MM_HINT_T0) };
    }
    #[cfg(not(any(target_arch = "aarch64", target_arch = "x86_64")))]
    let _ = value;
}

#[repr(transparent)]
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub(crate) struct Handle(u32);

impl Handle {
    pub const NONE: Self = Self(u32::MAX);

    #[inline]
    pub fn new(index: usize) -> Self {
        debug_assert!(index < (u32::MAX / 2) as usize);
        Self((index as u32) << 1)
    }

    #[inline]
    pub fn index(self) -> usize {
        (self.0 >> 1) as usize
    }

    #[inline]
    pub fn strand(self) -> usize {
        (self.0 & 1) as usize
    }

    #[inline]
    pub fn rev(self) -> Self {
        debug_assert!(self != Self::NONE);
        Self(self.0 ^ 1)
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Vertex {
    first: [Handle; 2],
}

impl Vertex {
    const EMPTY: Self = Self {
        first: [Handle::NONE; 2],
    };

    // Validated graph words use at most 62 bits. Only after dropping
    // the dictionary, cache the two fork flags in the vacant bits.
    const KEY: u64 = (1 << 62) - 1;

    fn fork_bit(v: Handle) -> u64 {
        1 << (62 + v.strand())
    }
}

#[repr(C)]
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Link {
    // dest[1] is the reverse of the source of the forward edge.
    dest: [Handle; 2],
    count: u32,
    // Offset of the second syncmer plus the two flags above. Zero means
    // the edge was observed with more than one signature.
    origin: u16,
    gap: u8,
    row: u8,
}

// SAFETY: transparent integer or C-layout integer fields without padding.
const _: () = assert!(size_of::<Vertex>() == 8 && size_of::<Link>() == 16);
unsafe impl crate::scratch::Plain for Vertex {}
unsafe impl crate::scratch::Plain for Link {}
unsafe impl crate::scratch::Plain for Handle {}
unsafe impl crate::scratch::Plain for Overhang {}

#[derive(Debug)]
pub(crate) struct Graph {
    memory: MemoryLimit,
    dir: Option<std::path::PathBuf>,
    pub k: usize,
    // Same ID in both arrays. During a split the dictionary owns keys
    // and the edge writer only needs the two incidence heads per ID.
    keys: Array<u64>,
    vertices: Array<Vertex>,
    links: Array<Link>,
    // Allocate the two next pointers only when an edge has a sibling
    // in an incidence list. Both orientations share the same row.
    siblings: Vec<Vec<[Handle; 2]>>,
}

/// Sequence beyond the last complete syncmer, recorded outwards at either
/// end of a read. A leading 1 encodes the length, including leading As.
/// There can be four observations per pair. Avoid two padding bytes per
/// observation and always copy the vertex by value (it may be unaligned).
#[repr(C, packed(2))]
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) struct Overhang {
    vertex: Handle,
    bases: u16,
}

const _: () = assert!(std::mem::size_of::<Overhang>() == 6);

impl Overhang {
    pub fn vertex(&self) -> Handle {
        self.vertex
    }

    pub fn set_vertex(&mut self, vertex: Handle) {
        self.vertex = vertex;
    }

    pub fn codes(&self) -> impl Iterator<Item = usize> + '_ {
        let n = self.bases.ilog2() / 2;
        (0..n)
            .rev()
            .map(move |i| ((self.bases >> (2 * i)) & 3) as usize)
    }
}

pub(crate) struct Builder {
    graph: Graph,
    index: Index,
    replay: bool,
    pub fragments: Fragments,
}

/// Return emptied seed buffers to the preparation workers. One buffer can
/// be in each output queue, one per producer and one with each writer.
/// Splitting the writer trades a producer and output slot for the extra
/// writer and the one slot between writers.
/// Taking before preparing bounds the pool by that same high-water mark.
pub(crate) struct PreparedPool(Option<std::sync::Mutex<Vec<Prepared>>>);

impl PreparedPool {
    pub fn new(memory: MemoryLimit) -> Self {
        Self(memory.bytes().is_none().then(Default::default))
    }

    pub fn take(&self) -> Prepared {
        self.0
            .as_ref()
            .and_then(|pool| pool.lock().unwrap().pop())
            .unwrap_or_default()
    }

    pub fn recycle(&self, mut batch: Prepared) {
        let Some(pool) = &self.0 else { return };
        // Do not pin unusually long or seed-dense batches for the whole pass.
        const MAX_BYTES: usize = 2 << 20;
        if batch.seeds.capacity() * size_of::<prepare::Seed>()
            + batch.reads.capacity() * size_of::<prepare::Read>()
            <= MAX_BYTES
        {
            batch.seeds.clear();
            batch.reads.clear();
            pool.lock().unwrap().push(batch);
        }
    }
}

fn check_handles(used: usize, seeds: usize) -> Result<()> {
    // A seed can add at most one vertex and one link. The final pair of
    // 32-bit handles is reserved for the empty-list sentinel.
    ensure!(
        used.saturating_add(seeds) <= (u32::MAX / 2) as usize,
        "sparse graph exceeds the 32-bit handle limit"
    );
    Ok(())
}

// The key word of every seed now contains its oriented handle. The
// vertex count includes this batch and no later one.
struct Resolved {
    batch: Prepared,
    vertices: usize,
}

impl Builder {
    pub fn new(k: usize) -> Self {
        Self {
            graph: Graph {
                k,
                memory: MemoryLimit::default(),
                dir: None,
                keys: Array::default(),
                vertices: Vec::new().into(),
                links: Vec::new().into(),
                siblings: Vec::new(),
            },
            index: Index::new(),
            replay: false,
            fragments: Fragments::default(),
        }
    }

    #[cfg(test)]
    pub fn add_read(&mut self, seq: &[u8]) -> Result<()> {
        let mut batch = Prepared::default();
        batch.push(seq, self.graph.k, false);
        self.consume(&batch)
    }

    pub fn budget(&mut self, memory: MemoryLimit, dir: Option<&std::path::Path>) {
        self.graph.memory = memory;
        self.graph.dir = dir.map(ToOwned::to_owned);
    }

    // After parallel handoff macOS can retain raw graph vectors past
    // compaction. Start each at the smallest anonymous mapping (1 MiB)
    // and grow through extend_hint as in corrected replay.
    #[cfg(target_os = "macos")]
    pub fn reserve_handoff(&mut self) {
        self.graph.keys.reserve_hint(1 << 17);
        self.graph.vertices.reserve_hint(1 << 17);
        self.graph.links.reserve_hint(1 << 16);
    }

    /// Use the correction table size as a rough diversity estimate before
    /// replay. Two of the STEP + 1 submer positions select a closed syncmer.
    /// This is only a capacity hint. Repeats, ties and the different word
    /// lengths can make the actual vertex and edge counts quite different.
    pub fn reserve_replay(&mut self, spectrum_slots: u64) {
        if self.graph.budget_bytes().is_some() {
            return;
        }
        let seeds = spectrum_slots.saturating_mul(2) / (STEP + 1) as u64;
        let capacity = seeds.min(u64::from(u32::MAX / 2)) as usize;
        self.replay = true;
        self.graph.keys.reserve_hint(capacity);
        self.graph.vertices.reserve_hint(capacity);
        self.graph.links.reserve_hint(capacity);
    }

    fn prepare_batch(&mut self, seeds: usize, reads: usize) -> Result<()> {
        let graph = &mut self.graph;
        let dir = graph.dir.as_deref();
        // Per seed allow 8 bytes each for key and heads, 16 for a link
        // and 16 for fragment runs. Count growth copies independently.
        let next = graph.vertices.len() + seeds;
        let on_disk = graph.disk_bytes() != 0;
        let growth = seeds as u64 * 48
            + if on_disk {
                self.index.disk_bytes().min(8 << 20)
            } else {
                self.index.growth(next)
                    + graph.keys.copy_bytes(seeds)
                    + graph.vertices.copy_bytes(seeds)
                    + graph.links.copy_bytes(seeds)
            };
        // Each prepared read can add two overhangs. Flush this sequential
        // buffer first, then reconsider the more expensive graph switch.
        let tails = &self.fragments.tails;
        let copy = if reads * 2 > tails.capacity() - tails.len() {
            std::mem::size_of_val(tails.as_slice()) as u64
        } else {
            0
        };
        if graph
            .memory
            .pressure(growth + copy + (reads * 2 * size_of::<Overhang>()) as u64)?
        {
            self.fragments.spill_ends(dir)?;
            if !on_disk {
                crate::memory::release_unused();
            }
            if graph.memory.pressure(growth)? {
                if on_disk {
                    graph.remap()?;
                    self.index.release()?;
                } else {
                    graph.keys.spill(dir)?;
                    graph.vertices.spill(dir)?;
                    graph.links.spill(dir)?;
                    self.index.spill(dir)?;
                    crate::memory::release_unused();
                }
            }
        }
        graph.keys.reserve_batch(seeds)?;
        graph.vertices.reserve_batch(seeds)?;
        graph.links.reserve_batch(seeds)?;
        self.index.prepare(graph, next)?;
        if graph.disk_bytes() > 0 && graph.memory.pressure(1 << 20)? {
            graph.remap()?;
            self.index.release()?;
        }
        graph.memory.check("graph construction")
    }

    pub fn scratch_bytes(&self) -> u64 {
        self.graph.disk_bytes() + self.index.disk_bytes()
    }

    /// Drive the input pipeline with the remaining thread budget and its
    /// ordered consumer. The caller is included in both budgets.
    pub fn write(
        &mut self,
        threads: usize,
        pool: &PreparedPool,
        run: impl FnOnce(usize, &mut (dyn FnMut(Prepared) -> Result<()> + Send)) -> Result<()>,
    ) -> Result<()> {
        if self.graph.budget_bytes().is_some() {
            // Pressure checks and migration need both arrays together.
            return run(threads, &mut |batch| {
                self.consume(&batch)?;
                pool.recycle(batch);
                Ok(())
            });
        }

        // Keep at least five preparation workers when reserving a second
        // writer. Below that threshold resolve and consume on one thread.
        if threads < 8 {
            if self.replay && self.graph.keys.is_empty() {
                self.index = Index::for_writer(self.graph.keys.capacity());
            }
            return run(threads, &mut |batch| {
                // Resolution checks vertex capacity. Check links too
                // before inserting the first key of this batch.
                check_handles(self.graph.links.len(), batch.seeds.len())?;
                let Resolved { batch, vertices } =
                    self.index.resolve(&mut self.graph.keys, batch)?;
                self.consume_batch::<true>(&batch, vertices)?;
                pool.recycle(batch);
                Ok(())
            });
        }

        debug_assert!(self.graph.vertices.is_empty());
        let mut keys = std::mem::take(&mut self.graph.keys);
        let mut index = Index::for_writer(keys.capacity());
        if keys.capacity() == 0 {
            keys.reserve_hint(1 << 17);
        }
        std::thread::scope(|scope| {
            let (send, tasks) = std::sync::mpsc::sync_channel::<Resolved>(1);
            let builder = &mut *self;
            let edges =
                std::thread::Builder::new().spawn_scoped(scope, move || -> Result<()> {
                    for Resolved { batch, vertices } in tasks {
                        builder.consume_batch::<true>(&batch, vertices)?;
                        pool.recycle(batch);
                    }
                    Ok(())
                })?;
            // The existing ordered consumer now owns the dictionary.
            // Disconnecting it unblocks dispatch if the edge writer fails.
            let result = run(threads - 1, &mut |batch| {
                let resolved = index.resolve(&mut keys, batch)?;
                send.send(resolved)
                    .map_err(|_| anyhow::anyhow!("edge writer disconnected"))
            });
            drop(send);
            edges.join().expect("edge writer panicked")?;
            result
        })?;
        self.index = index;
        debug_assert_eq!(self.graph.vertices.len(), keys.len());
        self.graph.keys = keys;
        Ok(())
    }

    pub fn consume(&mut self, batch: &Prepared) -> Result<()> {
        self.consume_batch::<false>(batch, 0)
    }

    #[inline]
    fn seed_vertex<const RESOLVED: bool>(&mut self, seed: &prepare::Seed) -> Handle {
        if RESOLVED {
            seed.handle()
        } else {
            let base = self.index.intern(&mut self.graph, seed.key());
            Handle(base.0 | seed.strand() as u32)
        }
    }

    fn consume_batch<const RESOLVED: bool>(
        &mut self,
        batch: &Prepared,
        vertices: usize,
    ) -> Result<()> {
        let used = self.graph.vertices.len().max(self.graph.links.len());
        check_handles(used, batch.seeds.len())?;
        if RESOLVED {
            // This batch already has exact IDs, even for repeated seeds.
            self.graph
                .vertices
                .extend_hint(vertices - self.graph.vertices.len());
            self.graph.links.extend_hint(batch.seeds.len());
            while self.graph.vertices.len() < vertices {
                self.graph.vertices.push(Vertex::EMPTY);
            }
        } else if self.graph.budget_bytes().is_some() {
            self.prepare_batch(batch.seeds.len(), batch.reads.len())?;
        } else {
            self.graph.keys.extend_hint(batch.seeds.len());
            self.graph.vertices.extend_hint(batch.seeds.len());
            self.graph.links.extend_hint(batch.seeds.len());
        }
        let mut start = 0;
        let mut probe = 0;
        for read in &batch.reads {
            if !RESOLVED && self.graph.disk_bytes() != 0 && start >= probe {
                probe = start + 512;
                if self.graph.memory.pressure(1 << 20)? {
                    self.index.release()?;
                    if self.graph.memory.pressure(1 << 20)? {
                        self.graph.remap()?;
                    }
                }
            }
            let seeds = &batch.seeds[start..read.end];
            if let Some(first) = seeds.first() {
                let mut current = self.seed_vertex::<RESOLVED>(first);
                if read.prefix != 1 {
                    self.fragments.tails.push(Overhang {
                        vertex: current.rev(),
                        bases: read.prefix,
                    });
                }
                for (i, pair) in seeds.windows(2).enumerate() {
                    if RESOLVED && HAS_PREFETCH {
                        self.graph.prefetch_transition(&batch.seeds, start + i);
                    }
                    let seed = &pair[1];
                    // Once IDs are resolved, every source is available
                    // independently of the preceding edge lookup. The
                    // one-pass writer carries the last exact match instead.
                    let from = if RESOLVED { pair[0].handle() } else { current };
                    let pos = seed.position;
                    let gap = pos - pair[0].position;
                    // Positions increase within a read. Leave the low bit
                    // clear until the orientation of the edge is known.
                    let offset = pos.min(usize::from(SATURATED_OFFSET)) as u16;
                    let origin = (offset << 2) | (u16::from(read.last) << 1);
                    // Before IDs are available the head can save an index
                    // lookup. Resolved batches compare handles in connect.
                    if !RESOLVED {
                        let edge = self.graph.first(from);
                        if edge != Handle::NONE && self.graph.gap(edge) == gap {
                            let node = self.graph.end(edge);
                            if node.strand() == seed.strand()
                                && self.graph.keys[node.index()] == seed.key()
                            {
                                self.graph.observe(edge, origin);
                                self.fragments.push(edge);
                                current = node;
                                continue;
                            }
                        }
                    }
                    let node = self.seed_vertex::<RESOLVED>(seed);
                    // Longer gaps contain an ambiguity. Never spell across it.
                    if gap <= STEP {
                        let edge = self.graph.connect(from, node, gap as u8, origin);
                        self.fragments.push(edge);
                    }
                    current = node;
                }
                if read.suffix != 1 {
                    self.fragments.tails.push(Overhang {
                        vertex: current,
                        bases: read.suffix,
                    });
                }
            }
            if read.last {
                self.fragments.finish_fragment();
            }
            start = read.end;
        }
        self.fragments.flush_batch()
    }

    #[cfg(test)]
    pub fn finish(self) -> (Graph, Fragments) {
        self.try_finish().unwrap()
    }

    pub fn try_finish(mut self) -> Result<(Graph, Fragments)> {
        // No more insertions. Free the lookup table before allocating
        // any remaining branch rows.
        drop(self.index);
        // Reconstruct newest-first incidence lists from the original IDs.
        // Downstream tie breaks must not depend on the last read at a fork.
        for i in (0..self.graph.vertices.len()).step_by(65536) {
            let end = (i + 65536).min(self.graph.vertices.len());
            self.graph.vertices[i..end].fill(Vertex::EMPTY);
            self.graph.checkpoint()?;
        }
        let resident = HAS_PREFETCH && self.graph.budget_bytes().is_none();
        for i in 0..self.graph.edges() {
            if i % 16384 == 0 {
                self.graph.checkpoint()?;
            }
            if resident {
                if let Some(link) = self.graph.links.get(i + 2 * PREFETCH_AHEAD) {
                    for v in link.dest {
                        prefetch(&self.graph.vertices, v.index());
                        prefetch(&self.graph.keys, v.index());
                    }
                }
            }
            self.graph.restore_edge(Handle::new(i));
        }
        self.graph.remap()?;
        Ok((self.graph, self.fragments))
    }
}

impl Graph {
    // Once the whole batch has IDs, we can overlap two dependent loads
    // with earlier transitions. A future vertex may have no edge yet, or
    // its head may change. The writer always checks the live head again.
    #[inline]
    fn prefetch_transition(&self, seeds: &[prepare::Seed], i: usize) {
        if let Some(seed) = seeds.get(i + 2 * PREFETCH_AHEAD) {
            prefetch(&self.vertices, seed.handle().index());
        }
        if let Some(seed) = seeds.get(i + PREFETCH_AHEAD) {
            let edge = self.first(seed.handle());
            prefetch(&self.links, edge.index());
        }
    }

    pub fn budget_bytes(&self) -> Option<u64> {
        self.memory.bytes()
    }

    pub fn disk_bytes(&self) -> u64 {
        self.keys.disk_bytes() + self.vertices.disk_bytes() + self.links.disk_bytes()
    }

    // Between walks there are no outstanding borrows. A fresh view
    // drops this process's resident pages without evicting the cached
    // graph from the OS or flushing the entire file to storage.
    pub fn remap(&mut self) -> Result<()> {
        self.keys.remap()?;
        self.vertices.remap()?;
        self.links.remap()
    }

    pub fn checkpoint(&mut self) -> Result<()> {
        if self.disk_bytes() != 0 && self.memory.pressure(1 << 20)? {
            self.remap()?;
            self.memory.check("graph traversal")?;
        }
        Ok(())
    }

    pub fn vertices(&self) -> usize {
        self.vertices.len()
    }

    pub fn edges(&self) -> usize {
        self.links.len()
    }

    /// Each worker scans contiguous vertices. Only the ordered writer
    /// mutates the graph, after all read-only scans have finished.
    pub fn scan(
        &mut self,
        threads: usize,
        visit: impl Fn(&Graph, Handle, &mut Vec<Handle>) + Sync,
    ) -> anyhow::Result<Vec<Vec<Handle>>> {
        let n = self.vertices();
        // File-backed walks must be able to drop resident pages without
        // invalidating another worker's pointers or flushing the file.
        if self.disk_bytes() != 0 {
            let mut out = Vec::new();
            for i in 0..n {
                if i % 4096 == 0 {
                    self.checkpoint()?;
                }
                visit(self, Handle::new(i), &mut out);
            }
            return Ok(vec![out]);
        }
        let workers = threads.min(n.div_ceil(128 * 1024)).max(1);
        let width = n.div_ceil(workers);
        crate::parallel::ordered(workers, |i| {
            let mut out = Vec::new();
            for j in i * width..((i + 1) * width).min(n) {
                visit(self, Handle::new(j), &mut out);
            }
            out
        })
    }

    pub fn states(&self) -> impl Iterator<Item = Handle> {
        (0..(self.vertices.len() as u32 * 2)).map(Handle)
    }

    #[inline]
    pub fn first(&self, vertex: Handle) -> Handle {
        self.vertices[vertex.index()].first[vertex.strand()]
    }

    #[inline]
    pub fn next(&self, edge: Handle) -> Handle {
        let row = self.links[edge.index()].row;
        if row == NO_ROW {
            Handle::NONE
        } else {
            self.siblings[edge.index() / LINKS_PER_BLOCK][usize::from(row)][edge.strand()]
        }
    }

    #[inline]
    fn push_row(block: &mut Vec<[Handle; 2]>, next: [Handle; 2]) -> u8 {
        debug_assert!(block.len() < LINKS_PER_BLOCK);
        let row = block.len() as u8;
        block.push(next);
        row
    }

    #[inline]
    fn next_pair_mut(&mut self, edge: Handle) -> &mut [Handle; 2] {
        let row = &mut self.links[edge.index()].row;
        let block = &mut self.siblings[edge.index() / LINKS_PER_BLOCK];
        if *row == NO_ROW {
            *row = Self::push_row(block, [Handle::NONE; 2]);
        }
        &mut block[usize::from(*row)]
    }

    #[inline]
    pub fn end(&self, edge: Handle) -> Handle {
        self.links[edge.index()].dest[edge.strand()]
    }

    #[inline]
    pub fn count(&self, edge: Handle) -> u32 {
        self.links[edge.index()].count
    }

    pub fn varied_starts(&self, edge: Handle) -> bool {
        self.links[edge.index()].origin == 0
    }

    pub fn repeated_start(&self, edge: Handle) -> bool {
        let link = &self.links[edge.index()];
        link.count >= 2 && (1..SATURATED_OFFSET).contains(&(link.origin >> 2))
    }

    /// Two or three identical starts are weak evidence for a minor arm
    /// when a stronger competitor has observations at different offsets.
    /// Keep raw depth for simplification and transcript coverage.
    pub fn branch_support(&self, edge: Handle) -> u32 {
        self.branch_evidence(edge).0
    }

    /// Effective support and the number of observations discounted to
    /// a single vote. Only small repeated-start groups are discounted.
    pub fn branch_evidence(&self, edge: Handle) -> (u32, u8) {
        let link = &self.links[edge.index()];
        if link.count <= 3 && self.repeated_start(edge) {
            let source = self.end(edge.rev()).rev();
            if self.fork(source)
                && self.outgoing(source).any(|other| {
                    let rival = &self.links[other.index()];
                    rival.count > link.count && rival.origin == 0
                })
            {
                return (1, link.count as u8);
            }
        }
        (link.count, 0)
    }

    #[inline]
    pub fn gap(&self, edge: Handle) -> usize {
        self.links[edge.index()].gap as usize
    }

    #[inline]
    pub fn outgoing(&self, v: Handle) -> impl Iterator<Item = Handle> + '_ {
        self.siblings_from(self.first(v))
    }

    /// Walk the rest of an incidence list, including the supplied edge.
    #[inline]
    pub fn siblings_from(&self, mut edge: Handle) -> impl Iterator<Item = Handle> + Clone + '_ {
        std::iter::from_fn(move || {
            if edge == Handle::NONE {
                return None;
            }
            let result = edge;
            edge = self.next(edge);
            Some(result)
        })
    }

    #[inline]
    pub fn fork(&self, v: Handle) -> bool {
        self.keys[v.index()] & Vertex::fork_bit(v) != 0
    }

    #[inline]
    pub fn branched(&self, v: Handle) -> bool {
        self.keys[v.index()] & !Vertex::KEY != 0
    }

    #[inline]
    pub fn linear(&self, v: Handle) -> bool {
        !self.branched(v) && !self.vertices[v.index()].first.contains(&Handle::NONE)
    }

    // Decode each packed byte in either direction. The reverse strand
    // reads bytes from low to high and complements the four calls within.
    const QUARTETS: [[[u8; 4]; 256]; 2] = {
        let mut table = [[[0; 4]; 256]; 2];
        let mut i = 0;
        while i < 256 {
            let mut j = 0;
            while j < 4 {
                let base = (i >> (6 - j * 2)) & 3;
                table[0][i][j] = b"ACGT"[base];
                table[1][i][3 - j] = b"TGCA"[base];
                j += 1;
            }
            i += 1;
        }
        table
    };

    pub fn append_vertex(&self, v: Handle, seq: &mut Vec<u8>) {
        let bits = self.keys[v.index()] & Vertex::KEY;
        let bytes = if v.strand() == 0 {
            (bits << (64 - 2 * self.k)).to_be_bytes()
        } else {
            bits.to_le_bytes()
        };
        let table = &Self::QUARTETS[v.strand()];
        let calls = bytes.map(|b| table[b as usize]);
        // Both directions leave any padding after the k calls.
        let end = seq.len() + self.k;
        seq.extend_from_slice(calls.as_flattened());
        seq.truncate(end);
    }

    // Let the compaction walk share its link and vertex loads with decoding.
    #[inline(always)]
    pub fn append(&self, edge: Handle, seq: &mut Vec<u8>) {
        const _: () = assert!(STEP == 8);
        let v = self.end(edge);
        let bits = self.keys[v.index()] & Vertex::KEY;
        // Only the last STEP calls in traversal order can be new.
        let bytes = if v.strand() == 0 {
            (bits as u16).to_be_bytes()
        } else {
            ((bits >> (2 * (self.k - STEP))) as u16).to_le_bytes()
        };
        let table = &Self::QUARTETS[v.strand()];
        let [[a, b, c, d], [e, f, g, h]] = bytes.map(|b| table[b as usize]);
        // Rotate the suffix to the low bytes for a fixed-size write.
        let word = u64::from_le_bytes([a, b, c, d, e, f, g, h]);
        let gap = self.gap(edge);
        let end = seq.len() + gap;
        seq.extend_from_slice(&word.rotate_left((8 * gap) as u32).to_le_bytes());
        seq.truncate(end);
    }

    #[inline]
    fn observe(&mut self, edge: Handle, origin: u16) {
        let link = &mut self.links[edge.index()];
        if link.origin != (origin | edge.strand() as u16) {
            link.origin = 0;
        }
        link.count = link.count.saturating_add(1);
    }

    #[inline]
    fn connect(&mut self, from: Handle, to: Handle, gap: u8, origin: u16) -> Handle {
        let first = self.first(from);
        if first != Handle::NONE && self.gap(first) == usize::from(gap) && self.end(first) == to {
            self.observe(first, origin);
            return first;
        }
        self.connect_after_head(from, to, gap, origin, first)
    }

    fn connect_after_head(
        &mut self,
        from: Handle,
        to: Handle,
        gap: u8,
        origin: u16,
        first: Handle,
    ) -> Handle {
        // A new vertex cannot already be a destination. At a busy fork
        // search both lists, starting past the tested forward head. If
        // either list ends, the edge is absent. A mirror has one incidence.
        let reverse = to.rev();
        let opposite = self.first(reverse);
        let mut back = opposite;
        let mut cursor = if first != Handle::NONE && opposite != Handle::NONE {
            self.next(first)
        } else {
            Handle::NONE
        };
        let mut prev = first;
        while cursor != Handle::NONE && back != Handle::NONE {
            let link = &self.links[cursor.index()];
            if link.dest[cursor.strand()] == to && link.gap == gap {
                self.observe(cursor, origin);
                // Promote only at this source. The opposite list stays in place.
                self.next_pair_mut(prev)[prev.strand()] = self.next(cursor);
                self.next_pair_mut(cursor)[cursor.strand()] = first;
                self.vertices[from.index()].first[from.strand()] = cursor;
                return cursor;
            }
            if from != reverse {
                if self.end(back) == from.rev() && self.gap(back) == usize::from(gap) {
                    self.observe(back.rev(), origin);
                    return back.rev();
                }
                back = self.next(back);
            }
            prev = cursor;
            cursor = self.next(cursor);
        }
        let id = Handle::new(self.links.len());
        if self.links.len().is_multiple_of(LINKS_PER_BLOCK) {
            self.siblings.push(Vec::new());
        }
        // Both heads are still live. Store the row with the new link
        // without rereading either incidence list.
        let row = if first != Handle::NONE || opposite != Handle::NONE {
            Self::push_row(
                &mut self.siblings[id.index() / LINKS_PER_BLOCK],
                [first, opposite],
            )
        } else {
            NO_ROW
        };
        self.links.push(Link {
            dest: [to, from.rev()],
            count: 1,
            origin,
            gap,
            row,
        });
        self.set_heads(id, from, reverse);
        id
    }

    #[inline]
    fn set_heads(&mut self, id: Handle, from: Handle, reverse: Handle) {
        self.vertices[from.index()].first[from.strand()] = id;
        // A self-mirror transition has just one incidence in this list.
        if from != reverse {
            self.vertices[reverse.index()].first[reverse.strand()] = id.rev();
        }
    }

    #[inline]
    fn restore_edge(&mut self, id: Handle) {
        let link = &self.links[id.index()];
        let [to, back] = link.dest;
        let from = back.rev();
        let reverse = to.rev();
        // Replaying insertion order gives each edge the same earlier
        // neighbors, regardless of promotions. A required row therefore
        // already exists. A promoted tail can also have a row to clear.
        if link.row != NO_ROW {
            let next = [self.first(from), self.first(reverse)];
            self.siblings[id.index() / LINKS_PER_BLOCK][usize::from(link.row)] = next;
            for (v, sibling) in [from, reverse].into_iter().zip(next) {
                if sibling != Handle::NONE {
                    self.keys[v.index()] |= Vertex::fork_bit(v);
                }
            }
        } else {
            debug_assert_eq!(self.first(from), Handle::NONE);
            debug_assert_eq!(self.first(reverse), Handle::NONE);
        }
        self.set_heads(id, from, reverse);
    }

    #[inline(always)]
    fn unlink(&mut self, source: Handle, edge: Handle) {
        // A live incidence on a non-fork is the entire list on this
        // strand. The opposite strand may still have several exits.
        if !self.fork(source) {
            debug_assert_eq!(self.first(source), edge);
            debug_assert_eq!(self.next(edge), Handle::NONE);
            self.vertices[source.index()].first[source.strand()] = Handle::NONE;
            return;
        }
        let next = self.next(edge);
        let mut cursor = self.first(source);
        if cursor == edge {
            self.vertices[source.index()].first[source.strand()] = next;
        } else {
            while self.next(cursor) != edge {
                cursor = self.next(cursor);
            }
            self.next_pair_mut(cursor)[cursor.strand()] = next;
        }
        // Only the transition from two incidences to one clears a flag.
        if self.next(self.first(source)) == Handle::NONE {
            self.keys[source.index()] &= !Vertex::fork_bit(source);
        }
    }

    #[inline(always)]
    pub fn remove(&mut self, edge: Handle) {
        let from = self.end(edge.rev()).rev();
        let reverse = self.end(edge).rev();
        self.unlink(from, edge);
        if from != reverse {
            self.unlink(reverse, edge.rev());
        }
        self.links[edge.index()].count = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn graph_writer_respects_the_thread_and_memory_plan() -> Result<()> {
        for memory in [MemoryLimit::default(), "1TiB".parse().unwrap()] {
            for threads in [1, 2, 3, 4, 6, 7, 8, 12] {
                let mut builder = Builder::new(21);
                builder.budget(memory, None);
                let pool = PreparedPool::new(memory);
                let result = builder.write(threads, &pool, |remaining, consume| {
                    let split = threads >= 8 && memory.bytes().is_none();
                    assert_eq!(remaining + usize::from(split), threads);
                    consume(Prepared::default())
                });
                if crate::memory::check_budget_result(memory, result)?.is_some() {
                    assert_eq!(builder.try_finish()?.0.vertices(), 0);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn split_reuses_replay_arrays_and_keeps_isolated_ids_after_join() -> Result<()> {
        let mut builder = Builder::new(21);
        builder.reserve_replay(1 << 20);
        let keys = builder.graph.keys.as_ptr();
        let heads = builder.graph.vertices.as_ptr();
        let pool = PreparedPool::new(MemoryLimit::default());
        let read = b"AAAAAAAAAAAAAAAAAAAAA";
        builder.write(8, &pool, |_, consume| {
            let mut batch = pool.take();
            batch.push(read, 21, true);
            consume(batch)
        })?;
        if cfg!(unix) {
            assert_eq!(builder.graph.keys.as_ptr(), keys);
            assert_eq!(builder.graph.vertices.as_ptr(), heads);
        }
        builder.add_read(read)?;
        assert_eq!(&builder.graph.keys[..], &[0]);
        assert_eq!(&builder.graph.vertices[..], &[Vertex::EMPTY]);
        assert_eq!(builder.try_finish()?.0.edges(), 0);
        Ok(())
    }

    #[test]
    fn split_writes_match_every_field_before_and_after_restoring_order() -> Result<()> {
        compare_writers(8, false)
    }

    #[test]
    fn direct_replay_matches_one_pass_through_growth_and_partial_batches() -> Result<()> {
        compare_writers(4, true)
    }

    #[test]
    fn uncorrected_single_writer_matches_one_pass_without_a_replay_hint() -> Result<()> {
        compare_writers(4, false)
    }

    #[test]
    fn repeated_transitions_keep_orientation_and_stop_at_gaps_and_read_ends() -> Result<()> {
        for (threads, memory) in [
            (4, MemoryLimit::default()),
            (8, MemoryLimit::default()),
            (4, "1GiB".parse().unwrap()),
        ] {
            let mut writer = Builder::new(21);
            writer.budget(memory, None);
            let pool = PreparedPool::new(memory);
            let result = writer.write(threads, &pool, |_, consume| {
                let mut batch = pool.take();
                batch.push(&[b'A'; 23], 21, false);
                batch.push(&[b'T'; 22], 21, true);
                batch.push(b"NNN", 21, true);
                let gapped = [&[b'C'; 21][..], b"N", &[b'A'; 22]].concat();
                batch.push(&gapped, 21, true);
                batch.push(&[b'C'; 22], 21, true);
                consume(batch)
            });
            if crate::memory::check_budget_result(memory, result)?.is_none() {
                continue;
            }
            let a = Handle::new(0);
            let c = Handle::new(1);
            assert_eq!(writer.graph.vertices(), 2);
            assert_eq!(writer.graph.edges(), 2);
            assert_eq!(writer.graph.count(a), 4);
            assert!(writer.graph.varied_starts(a));
            assert_eq!(writer.graph.links[c.index()].origin, (1 << 2) | 2);
            let mut runs = writer.fragments.runs();
            assert!(runs.next().unwrap().eq([(a, 1), (a, 1), (a.rev(), 1)]));
            assert!(runs.next().unwrap().eq([(a, 1)]));
            assert!(runs.next().unwrap().eq([(c, 1)]));
            assert!(runs.next().is_none());
        }
        Ok(())
    }

    #[test]
    fn lookahead_across_reads_keeps_insertions_and_promotions_in_order() -> Result<()> {
        for threads in [4, 8] {
            let mut writer = Builder::new(21);
            let pool = PreparedPool::new(MemoryLimit::default());
            writer.write(threads, &pool, |_, consume| {
                let mut initial = pool.take();
                initial.push(&[b'A'; 22], 21, true);
                consume(initial)?;

                // The first 32 seeds see the reverse self-loop. Looking
                // ahead from here sees the old A head, before A forks
                // toward C and the next A loop promotes it again.
                let mut batch = pool.take();
                batch.push(&[b'T'; 52], 21, false);
                batch.push(&[[b'A'; 21], [b'C'; 21]].concat(), 21, true);
                batch.push(b"NNN", 21, true);
                batch.push(&[b'A'; 22], 21, true);
                batch.push(&[b'T'; 52], 21, true);
                consume(batch)
            })?;
            let a = Handle::new(0);
            let branch = Handle::new(1);
            assert_eq!(writer.graph.count(a), 64);
            assert_eq!(writer.graph.count(branch), 1);
            assert!(writer.graph.outgoing(a).eq([a, branch]));
            assert!(writer.graph.outgoing(a.rev()).eq([a.rev()]));
            let (graph, fragments) = writer.try_finish()?;
            assert!(graph.outgoing(a).eq([branch, a]));
            assert!(graph.fork(a));
            assert!(!graph.fork(a.rev()));
            let mut runs = fragments.runs();
            assert!(runs.next().unwrap().eq([(a, 1)]));
            let mut pair = runs.next().unwrap();
            assert!(pair.by_ref().take(31).eq([(a.rev(), 1); 31]));
            assert_eq!(pair.next().unwrap().0, branch);
            assert!(runs.next().unwrap().eq([(a, 1)]));
            assert!(runs.next().unwrap().eq([(a.rev(), 1); 31]));
            assert!(runs.next().is_none());
        }
        Ok(())
    }

    fn compare_writers(threads: usize, replay: bool) -> Result<()> {
        fn assert_graph(a: &Graph, b: &Graph) {
            assert_eq!(a.k, b.k);
            assert_eq!(a.keys.len(), a.vertices());
            assert_eq!(&a.keys[..], &b.keys[..]);
            assert_eq!(&a.vertices[..], &b.vertices[..]);
            assert_eq!(&a.links[..], &b.links[..]);
            assert_eq!(a.siblings, b.siblings);
            for v in a.states() {
                assert!(a.outgoing(v).eq(b.outgoing(v)));
            }
        }
        fn runs(f: &Fragments) -> Vec<Vec<(Handle, u8)>> {
            f.runs().map(Iterator::collect).collect()
        }
        let mut direct = Builder::new(21);
        let mut writer = Builder::new(21);
        let pool = PreparedPool::new(MemoryLimit::default());
        let mut x = 91u64;
        let mut random = || {
            (0..143)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(x >> 62) as usize]
                })
                .collect::<Vec<_>>()
        };
        let common = random();
        let reverse: Vec<_> = common
            .iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        if replay {
            writer.reserve_replay(1 << 20);
        } else {
            #[cfg(target_os = "macos")]
            writer.reserve_handoff();
        }
        writer.write(threads, &pool, |remaining, consume| {
            assert_eq!(remaining, if threads == 4 { 4 } else { 7 });
            for n in [0, 1, 127].into_iter().chain([1024; 9]).chain([7]) {
                let mut batch = pool.take();
                for i in 0..n {
                    let mut seq = random();
                    seq[..55].copy_from_slice(&common[..55]);
                    if i % 7 == 0 {
                        seq[64] = b'N';
                    }
                    batch.push(&seq, 21, false);
                    let mate = match i % 5 {
                        0 => &reverse[..],
                        1 => b"NNN",
                        2 => &common[7..],
                        _ => &common,
                    };
                    batch.push(mate, 21, true);
                }
                direct.consume(&batch)?;
                consume(batch)?;
            }
            Ok(())
        })?;
        assert!(direct.graph.vertices() > 1 << 17);
        assert!(direct.graph.links.iter().any(|e| e.count > 1000));
        assert!(!direct.fragments.tails.is_empty());
        assert_eq!(runs(&direct.fragments), runs(&writer.fragments));
        assert_eq!(direct.fragments.tails, writer.fragments.tails);
        assert_graph(&direct.graph, &writer.graph);
        assert_graph(&direct.try_finish()?.0, &writer.try_finish()?.0);
        Ok(())
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn uncorrected_graph_uses_anonymous_arrays_only_for_handoff() -> Result<()> {
        let reads = tempfile::NamedTempFile::new()?;
        std::fs::write(
            reads.path(),
            b">r\nACGTAGCTATCGATCGAGCTAGCGATTAGCTAGGCTATCGATCGATCG\n",
        )?;
        let mut config = crate::Config::new(reads.path(), "out.fa");
        config.correction = crate::Correction::Off;
        config.k = 21;
        let library = crate::Library::new(reads.path(), None);
        let unlimited = MemoryLimit::default();
        for (threads, memory, mapped) in [
            (2, unlimited, false),
            (3, unlimited, true),
            (3, "1TiB".parse().unwrap(), false),
        ] {
            let (graph, _, _, _) =
                crate::input::load_from(&config, library, threads, memory, None, vec![], false)?;
            assert!(graph.edges() > 0);
            assert_eq!(graph.keys.is_anonymous(), mapped);
            assert_eq!(graph.vertices.is_anonymous(), mapped);
            assert_eq!(graph.links.is_anonymous(), mapped);
            assert_eq!(graph.disk_bytes(), 0);
        }
        Ok(())
    }

    #[test]
    fn prepared_buffers_return_empty_and_keep_capacity_only_for_ordinary_batches() {
        let pool = PreparedPool::new(MemoryLimit::default());
        let mut batch = pool.take();
        batch.push(&[b'A'; 101], 25, true);
        let capacities = (batch.seeds.capacity(), batch.reads.capacity());
        assert!(!batch.seeds.is_empty() && !batch.reads.is_empty());
        pool.recycle(batch);
        let mut batch = pool.take();
        assert!(batch.seeds.is_empty() && batch.reads.is_empty());
        assert_eq!((batch.seeds.capacity(), batch.reads.capacity()), capacities);
        batch
            .seeds
            .reserve_exact((2 << 20) / size_of::<prepare::Seed>() + 1);
        pool.recycle(batch);
        assert_eq!(pool.take().seeds.capacity(), 0);

        let budgeted = PreparedPool::new("1G".parse().unwrap());
        let mut batch = budgeted.take();
        batch.push(&[b'A'; 101], 25, true);
        budgeted.recycle(batch);
        assert_eq!(budgeted.take().seeds.capacity(), 0);
    }

    #[test]
    fn two_terminal_arms_keep_support_thresholds_and_stable_ties() {
        // The longer arm can be shallow, but a single short edge cannot
        // supply a matching prefix for all five edges.
        for (length, depth, other, remove) in [
            (1, 2, 3, true),
            (5, 1, 4, true),
            (5, 1, 3, false),
            (5, 2, 4, false),
            (1, 2, 2, true),
        ] {
            for newest in [true, false] {
                let mut b = Builder::new(25);
                let v: [Handle; 7] =
                    std::array::from_fn(|i| b.index.intern(&mut b.graph, i as u64));
                let mut add = |i: usize, j: usize, count: u32| {
                    let e = b.graph.connect(v[i], v[j], 8, 12);
                    b.graph.links[e.index()].count = count;
                };
                if newest {
                    add(0, 6, other);
                }
                for i in 0..length {
                    add(i, i + 1, depth);
                }
                if !newest {
                    add(0, 6, other);
                }
                let mut graph = b.finish().0;
                let tips = graph.simplify().tips;
                assert_eq!(
                    tips,
                    usize::from(remove),
                    "{length} {depth} {other} {newest}"
                );
                let ends = graph
                    .outgoing(v[0])
                    .map(|e| graph.end(e))
                    .collect::<Vec<_>>();
                if remove {
                    // Equal rank selects the first arm in newest-first order.
                    let kept = if depth == other && !newest {
                        v[1]
                    } else {
                        v[6]
                    };
                    assert_eq!(ends, [kept]);
                } else {
                    assert_eq!(ends.len(), 2);
                }
            }
        }
    }

    #[test]
    fn earlier_removals_invalidate_reverse_forks_before_commit() -> Result<()> {
        // Two forks per copy. The first removes the weakest incoming
        // edge at v, changing which arm the reverse fork should remove.
        // Place some reverse forks in a second, partial prediction group.
        // It observes the committed first group, while the others must
        // detect edits made within their own group after prediction.
        const COPIES: usize = 32_781;
        let build = || {
            let mut b = Builder::new(25);
            let starts: Vec<_> = (0..COPIES)
                .map(|i| b.index.intern(&mut b.graph, (5 * i) as u64))
                .collect();
            for (i, u) in starts.into_iter().enumerate() {
                let [v, tip, a, z] =
                    std::array::from_fn(|j| b.index.intern(&mut b.graph, (5 * i + j + 1) as u64));
                for (from, to, count) in [(u, v, 1), (u, tip, 6), (a, v, 2), (z, v, 6)] {
                    let edge = b.graph.connect(from, to, 3, 12);
                    b.graph.links[edge.index()].count = count;
                }
            }
            b.finish().0
        };
        let mut serial = build();
        let expected = serial.simplify();
        assert_eq!(expected.tips, 2 * COPIES);
        for threads in [3, 8] {
            let mut graph = build();
            assert_eq!(graph.simplify_parallel(threads)?, expected);
            for v in graph.states() {
                assert!(graph.outgoing(v).eq(serial.outgoing(v)));
            }
        }
        Ok(())
    }

    #[test]
    fn strand_decoding_appends_only_the_requested_bases_at_every_width() {
        for k in (15..=31).step_by(2) {
            let mut builder = Builder::new(k);
            let bits = 0x31b0_e4c2_a5f4_9637 & (mintx_kmer::bit_mask(k) as u64);
            let v = builder.index.intern(&mut builder.graph, bits);
            let from = builder.index.intern(&mut builder.graph, 0);
            for end in [v, v.rev()] {
                for gap in 1..=STEP {
                    builder.graph.connect(from, end, gap as u8, 12);
                }
            }
            let g = builder.finish().0;
            assert!(g.fork(v) && g.fork(v.rev()));
            let forward = mintx_kmer::decode_kmer(bits.into(), k);
            let reverse = mintx_kmer::reverse_complement_sequence(&forward);
            let mut actual = b"prefix".to_vec();
            let mut expected = actual.clone();
            for edge in g.outgoing(from) {
                let end = g.end(edge);
                let bases = if end == v { &forward } else { &reverse };
                g.append_vertex(end, &mut actual);
                g.append(edge, &mut actual);
                expected.extend_from_slice(bases);
                expected.extend_from_slice(&bases[k - g.gap(edge)..]);
            }
            assert_eq!(actual, expected, "k={k}");
        }
    }

    #[test]
    fn cached_forks_track_both_lists_without_changing_full_width_words() {
        let mut builder = Builder::new(31);
        let keys = [0x3123_4567_89ab_cdef, 0x2543_210f_edcb_a987, 3];
        let [v, a, b] = keys.map(|key| builder.index.intern(&mut builder.graph, key));
        let g = &mut builder.graph;
        let mut edges = Vec::new();
        for gap in 1..=STEP {
            edges.push(g.connect(v, a, gap as u8, 12));
            edges.push(g.connect(v.rev(), b.rev(), gap as u8, 12));
        }
        edges.push(g.connect(v, v.rev(), 3, 12));
        // Promote the oldest edge before restoring the incidence order.
        assert_eq!(g.connect(v, a, 1, 12), edges[0]);
        let (mut g, _) = builder.finish();
        loop {
            for h in g.states() {
                let degree = |x| g.outgoing(x).count();
                assert_eq!(g.fork(h), degree(h) > 1);
                assert_eq!(g.linear(h), degree(h) == 1 && degree(h.rev()) == 1);
                let mut bases = mintx_kmer::decode_kmer(keys[h.index()].into(), 31);
                if h.strand() == 1 {
                    bases = mintx_kmer::reverse_complement_sequence(&bases);
                }
                let mut actual = Vec::new();
                g.append_vertex(h, &mut actual);
                assert_eq!(actual, bases);
                for incoming in g.outgoing(h.rev()) {
                    let edge = incoming.rev();
                    actual.clear();
                    g.append(edge, &mut actual);
                    assert_eq!(actual, bases[31 - g.gap(edge)..]);
                }
            }
            if edges.is_empty() {
                break;
            }
            let edge = edges.remove(edges.len() / 2);
            g.remove(edge);
        }
    }

    #[cfg(any(target_os = "macos", target_os = "linux"))]
    #[test]
    fn migrating_mid_batch_stream_keeps_graph_ids_counts_and_ends() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let limit = "1TiB".parse::<MemoryLimit>().unwrap();
        let mut ram = Builder::new(21);
        let mut disk = Builder::new(21);
        disk.budget(limit, Some(dir.path()));
        let mut x = 4711u64;
        for i in 0..240 {
            let seq = (0..155)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                    b"ACGT"[(x >> 62) as usize]
                })
                .collect::<Vec<_>>();
            if i == 10 {
                disk.graph.keys.spill(Some(dir.path()))?;
                disk.graph.vertices.spill(Some(dir.path()))?;
                disk.graph.links.spill(Some(dir.path()))?;
                disk.index.spill(Some(dir.path()))?;
                disk.fragments.spill_ends(Some(dir.path()))?;
            }
            for b in [&mut ram, &mut disk] {
                b.add_read(&seq)?;
                b.add_read(&seq[5..])?;
            }
        }
        let (mut a, mut left) = ram.try_finish()?;
        let (mut b, mut right) = disk.try_finish()?;
        assert_eq!((a.vertices(), a.edges()), (b.vertices(), b.edges()));
        assert_eq!(&a.keys[..], &b.keys[..]);
        assert_eq!(&a.vertices[..], &b.vertices[..]);
        assert!(b.keys.disk_bytes() > 0 && b.vertices.disk_bytes() > 0);
        assert_eq!(
            b.disk_bytes(),
            b.keys.disk_bytes() + b.vertices.disk_bytes() + b.links.disk_bytes()
        );
        for v in a.states() {
            assert!(a.outgoing(v).eq(b.outgoing(v)));
            for e in a.outgoing(v) {
                assert_eq!(
                    (a.count(e), a.end(e), a.gap(e)),
                    (b.count(e), b.end(e), b.gap(e))
                );
            }
        }
        assert_eq!(a.simplify(), b.simplify());
        let compact =
            |g, f| crate::compact::Compact::build_with_limit(g, f, limit, 1, Some(dir.path()));
        let (a, t1, ends1) = compact(a, &mut left)?;
        let (b, t2, ends2) = compact(b, &mut right)?;
        assert!(t1.disk_bytes() == 0 && t2.disk_bytes() > 0);
        assert!(ends1.0 > 0);
        assert_eq!(ends1, ends2);
        assert_eq!(a.segments.len(), b.segments.len());
        for (x, y) in a.segments.iter().zip(&b.segments) {
            assert_eq!(a.bases(x), b.bases(y));
        }
        Ok(())
    }

    #[test]
    fn duplicate_at_a_busy_fork_respects_direction_gap_and_reverse_origin() {
        let mut b = Builder::new(21);
        let g = &mut b.graph;
        let source = b.index.intern(g, 0);
        let end = b.index.intern(g, 1);
        let edge = g.connect(source, end, 3, 12);
        for i in 2..35 {
            let v = b.index.intern(g, i);
            g.connect(source, v, 4, 16);
        }
        assert_eq!(g.connect(source, end, 3, 12), edge);
        assert!(g.repeated_start(edge));
        assert_ne!(g.connect(source, end, 4, 12), edge);
        assert_eq!(g.connect(end.rev(), source.rev(), 3, 12), edge.rev());
        assert_eq!(g.count(edge), 3);
        assert!(g.varied_starts(edge));
        assert_eq!(g.edges(), 35);
    }

    #[test]
    fn compaction_respects_reverse_forks_and_folded_paths() {
        let mut builder = Builder::new(21);
        let g = &mut builder.graph;
        let [a, b, c, d, e, f, h, i] =
            std::array::from_fn(|key| builder.index.intern(g, key as u64));
        // One exit from c, but two entrances. Neither path may own the exit.
        let left = g.connect(a, c, 2, 12);
        let right = g.connect(b, c, 3, 12);
        let exit = g.connect(c, d, 4, 12);
        // The fold returns to an edge already seen in the other direction.
        let approach = g.connect(e, f, 2, 12);
        let fold = g.connect(f, f.rev(), 3, 12);
        // With a fold at each end there is no boundary. Starting on
        // the first fold must still allow the walk to cross to the last.
        let start = g.connect(h, h.rev(), 3, 12);
        let middle = g.connect(h.rev(), i, 4, 12);
        let end = g.connect(i, i.rev(), 5, 12);

        let (compact, map, _) = crate::compact::Compact::build(builder.finish().0, Vec::new());
        assert_eq!(compact.segments.len(), 5);
        for (edge, span) in [(left, 2), (right, 3), (exit, 4), (approach, 5), (start, 12)] {
            assert_eq!(compact.span(map.get(edge).unwrap()), span);
        }
        assert_eq!(map.get(approach), map.get(fold));
        assert_eq!(map.get(start), map.get(middle));
        assert_eq!(map.get(start), map.get(end));
    }

    #[test]
    fn dense_forks_keep_both_incidence_lists_across_storage_blocks() {
        let mut builder = Builder::new(21);
        let g = &mut builder.graph;
        let from = builder.index.intern(g, 0);
        let to = builder.index.intern(g, 1);
        let mut exits = Vec::new();
        let mut entries = Vec::new();
        for i in 2..302 {
            let via = builder.index.intern(g, i);
            exits.push(g.connect(from, via, 3, 12));
            entries.push(g.connect(via, to, 4, 16).rev());
        }
        // Even the first edges now have successors. Finishing restores
        // their original positions at the ends of the lists.
        for i in (0..exits.len()).step_by(3) {
            assert_eq!(g.connect(from, g.end(exits[i]), 3, 12), exits[i]);
            assert_eq!(g.connect(to.rev(), g.end(entries[i]), 4, 16), entries[i]);
        }
        let rows: Vec<_> = g.siblings.iter().map(Vec::len).collect();
        let (mut g, _) = builder.finish();
        assert!(g.siblings.iter().map(Vec::len).eq(rows));
        for (v, edges) in [(from, exits), (to.rev(), entries)] {
            assert!(g.outgoing(v).eq(edges.iter().rev().copied()));
            for &x in edges.iter().step_by(3) {
                g.remove(x);
            }
            let kept = edges
                .into_iter()
                .enumerate()
                .rev()
                .filter_map(|(i, x)| (i % 3 != 0).then_some(x));
            assert!(g.outgoing(v).eq(kept));
        }
        assert_eq!(std::mem::size_of::<Link>(), 16);
    }

    #[test]
    fn returning_to_either_side_of_a_fork_preserves_final_edge_order() {
        let mut builder = Builder::new(21);
        let g = &mut builder.graph;
        let [from, a, b, c] = [1, 2, 3, 4].map(|key| builder.index.intern(g, key));
        let main = g.connect(from, a, 3, 12);
        assert_eq!(g.links[main.index()].row, NO_ROW);
        let alt = g.connect(from, b, 4, 16);
        let other = g.connect(c, a, 3, 12);
        let mirror = g.connect(from, from.rev(), 5, 20);
        assert_eq!(g.first(from), mirror);
        assert_eq!(g.first(a.rev()), other.rev());

        // Finding an older edge can promote either incidence independently.
        assert_eq!(g.connect(from, a, 3, 12), main);
        assert_eq!(g.first(from), main);
        assert_eq!(g.first(a.rev()), other.rev());
        assert_eq!(g.connect(a.rev(), from.rev(), 3, 12), main.rev());
        assert_eq!(g.first(a.rev()), main.rev());
        assert_eq!(g.connect(from, b, 4, 16), alt);

        let row = g.links[main.index()].row;
        assert_ne!(row, NO_ROW);
        let (mut g, _) = builder.finish();
        assert_eq!(g.links[main.index()].row, row);
        assert_eq!(
            g.siblings[main.index() / LINKS_PER_BLOCK][usize::from(row)],
            [Handle::NONE; 2]
        );
        assert_eq!(g.edges(), 4);
        assert_eq!(g.count(main), 3);
        assert_eq!(g.count(alt), 2);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [mirror, alt, main]);
        assert_eq!(
            g.outgoing(a.rev()).collect::<Vec<_>>(),
            [other.rev(), main.rev()]
        );
        g.remove(alt);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [mirror, main]);
        assert_eq!(g.first(b.rev()), Handle::NONE);
        g.remove(mirror);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [main]);
        // The promoted edge still has a row, but is now the only exit at
        // one end and the tail of a fork at the other. Remove it backwards.
        g.remove(main.rev());
        assert_eq!(g.first(from), Handle::NONE);
        assert_eq!(g.outgoing(a.rev()).collect::<Vec<_>>(), [other.rev()]);
        assert!(!g.fork(a.rev()));
        g.remove(other);
        assert!(g.states().all(|v| g.first(v) == Handle::NONE));
    }
}
