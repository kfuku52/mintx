//! Compute independent ranges concurrently and reduce in input order.
pub(crate) fn ordered<T: Send>(
    workers: usize,
    work: impl Fn(usize) -> T + Sync,
) -> anyhow::Result<Vec<T>> {
    if workers == 1 {
        return Ok(vec![work(0)]);
    }
    let work = &work;
    std::thread::scope(|scope| {
        let mut tasks = Vec::new();
        for i in 1..workers {
            tasks.push(std::thread::Builder::new().spawn_scoped(scope, move || work(i))?);
        }
        let mut parts = vec![work(0)];
        for t in tasks {
            parts.push(t.join().expect("worker panicked"));
        }
        Ok(parts)
    })
}

/// Assign disjoint contiguous slices to workers, with the first slice
/// on the calling thread. The offset is relative to the entire input.
pub(crate) fn for_chunks_mut<T: Send>(
    values: &mut [T],
    workers: usize,
    work: impl Fn(usize, &mut [T]) + Sync,
) -> anyhow::Result<()> {
    if workers <= 1 || values.len() <= 1 {
        work(0, values);
        return Ok(());
    }
    let width = values.len().div_ceil(workers);
    let (first, rest) = values.split_at_mut(width);
    let work = &work;
    std::thread::scope(|scope| {
        for (i, chunk) in rest.chunks_mut(width).enumerate() {
            std::thread::Builder::new()
                .spawn_scoped(scope, move || work((i + 1) * width, chunk))?;
        }
        work(0, first);
        Ok(())
    })
}
