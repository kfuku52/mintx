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
