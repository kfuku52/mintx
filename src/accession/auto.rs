//! Keep provider selection outside the download loop. Each candidate owns
//! an entire library and a locked cache, even when a later mate fails.
use std::{fs, thread, time::Duration};

use anyhow::{Context, Result};

use super::{
    cache::{Cache, Progress},
    ddbj, ena, http, locate, taxonomy, Download, Offer, ReadSource, Resolved, RunCache,
};

// A transport or file-availability error permits another provider.
// Conflicting identity evidence must survive that fallback boundary.
#[derive(Debug)]
pub(super) struct Conflict;

impl std::fmt::Display for Conflict {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str("invalid provider identity evidence")
    }
}

enum Discovery {
    Ena(Vec<u8>),
    Offer(Offer),
}

fn lookup(
    source: ReadSource,
    download: &Download,
    run: &str,
    timeout: Duration,
) -> Result<Discovery> {
    match source {
        ReadSource::Ena => ena::fetch(run, timeout, download.catalog.is_some()).map(Discovery::Ena),
        ReadSource::Ddbj => {
            ddbj::lookup(run, timeout, download.catalog.as_ref()).map(Discovery::Offer)
        }
        ReadSource::Sra => {
            let file = locate(run, download.sra_lite, timeout, download.catalog.as_ref())?;
            let (size, md5) = file.expected.as_ref().unwrap();
            let record = format!("{size} {md5}\n").into_bytes();
            Ok(Discovery::Offer(Offer {
                files: vec![(format!("{run}.{}", download.extension()), file)],
                record,
                tax_id: None,
            }))
        }
        ReadSource::Auto => unreachable!(),
    }
}

struct Candidate {
    cache: Cache,
    offer: Offer,
    pending: Option<ddbj::Mate>,
    progress: Vec<Progress>,
    seconds: Option<f64>,
}

impl Candidate {
    fn verified(&self) -> bool {
        self.progress
            .iter()
            .all(|p| matches!(p, Progress::Verified(_)))
    }

    fn observe(&mut self, sample: &http::Sample, compare: bool) {
        // Only the first file was sampled. A second mate has its own
        // validator and may have a different total length.
        self.progress[0].reconcile(sample);
        if let Some(mate) = self.pending.take().filter(|m| m.confirmed(sample)) {
            self.progress[0] = Progress::DdbjMate(mate);
        }
        if compare {
            let sizes = self
                .offer
                .files
                .iter()
                .map(|(_, f)| f.expected.as_ref().map(|e| e.0));
            self.seconds = Some(estimate(sample, sizes, &self.progress));
        }
    }

    fn saved(&self) -> u64 {
        self.progress
            .iter()
            .map(Progress::bytes)
            .fold(0, u64::saturating_add)
    }
}

// Use one short sample per source. Assume equal mates if size is unknown.
// Charge at least the observed sample time and avoid division by clock zero.
fn estimate(
    sample: &http::Sample,
    sizes: impl Iterator<Item = Option<u64>>,
    progress: &[Progress],
) -> f64 {
    let mut remaining = 0u64;
    let mut requests = 0;
    for (size, state) in sizes.zip(progress) {
        let bytes = match state {
            Progress::Partial(saved) => size.unwrap_or(sample.total).saturating_sub(*saved),
            Progress::DdbjPrefix(saved) => saved.total - saved.offset,
            Progress::Verified(_) | Progress::DdbjMate(_) => continue,
        };
        remaining = remaining.saturating_add(bytes);
        requests += 1;
    }
    if requests == 0 {
        return 0.0;
    }
    let scale = remaining as f64 / sample.bytes as f64;
    sample.latency.as_secs_f64() * requests as f64
        + sample.transfer.as_secs_f64().max(1e-6) * scale.max(1.0)
}

// At most three independent, deadline-bounded lookups or probes. Collect
// results in source order so scheduling never breaks ties.
fn parallel<T: Sync, U: Send>(
    items: &[T],
    task: impl Fn(&T) -> Result<U> + Sync,
) -> Vec<Result<U>> {
    thread::scope(|scope| {
        let handles: Vec<_> = items
            .iter()
            .map(|item| scope.spawn(|| task(item)))
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().expect("read source worker panicked"))
            .collect()
    })
}

fn candidates(
    mut caches: Vec<Cache>,
    download: &Download,
    run: &str,
    auto: bool,
) -> Result<(Vec<Candidate>, Option<u32>)> {
    let timeout = Duration::from_secs(if auto { 5 } else { 60 });
    for cache in &mut caches {
        cache.watch_taxonomy()?;
        if download.catalog.is_some() {
            cache.watch_workflow_taxon()?;
        }
    }
    let results = parallel(&caches, |c| lookup(c.source, download, run, timeout));
    let mut candidates = Vec::new();
    let mut observed = None;
    for (mut cache, result) in caches.into_iter().zip(results) {
        cache.recheck()?;
        let result = match result {
            Ok(Discovery::Ena(bytes)) => {
                if let Some(policy) = &download.catalog {
                    observed = taxonomy::observe(&bytes, run, policy)?;
                }
                ena::offer(bytes, run)
            }
            Ok(Discovery::Offer(offer)) => Ok(offer),
            Err(e) => Err(e),
        };
        let offer = match result {
            Ok(offer) => offer,
            Err(e) if auto && !http::local_failure(&e) && !e.is::<Conflict>() => {
                eprintln!("mintx: {run} {} unavailable: {e:#}", cache.source.label());
                continue;
            }
            Err(e) => return Err(e),
        };
        observed = observed.or(offer.tax_id);
        if let Some(policy) = &download.catalog {
            if cache.source == ReadSource::Ddbj {
                policy.check_ddbj_layout(run, offer.files.len())?;
            }
        }
        let progress = cache.track_progress(&offer)?;
        let pending = if cache.source == ReadSource::Ddbj {
            ddbj::pending_mate(&cache.dir, &offer)?
        } else {
            None
        };
        candidates.push(Candidate {
            cache,
            offer,
            pending,
            progress,
            seconds: None,
        });
    }
    // Fresh ENA/NCBI metadata can verify every file even when the local
    // marker is missing. Repair it without probing any file servers.
    if let Some(i) = candidates.iter().position(Candidate::verified) {
        candidates.swap(0, i);
        return Ok((candidates, observed));
    }
    let compare = candidates.len() > 1;
    if compare || candidates.iter().any(|c| c.pending.is_some()) {
        let results = parallel(&candidates, |c| {
            let first = &c.offer.files[0].1;
            http::probe(
                &first.urls[0],
                first.expected.as_ref().map(|e| e.0),
                compare,
            )
        });
        for (c, result) in candidates.iter_mut().zip(results) {
            c.cache.recheck()?;
            match result {
                Ok(sample) => c.observe(&sample, compare),
                Err(e) if http::local_failure(&e) => return Err(e),
                Err(e) if !compare => {
                    eprintln!("mintx: {run} cannot confirm DDBJ mate, downloading again: {e:#}")
                }
                Err(e) => eprintln!(
                    "mintx: {run} {} probe failed, keeping as fallback: {e:#}",
                    c.cache.source.label()
                ),
            }
        }
        candidates.sort_by(|a, b| {
            a.seconds
                .unwrap_or(f64::INFINITY)
                .total_cmp(&b.seconds.unwrap_or(f64::INFINITY))
                .then_with(|| b.saved().cmp(&a.saved()))
        });
    }
    Ok((candidates, observed))
}

pub(super) fn resolve(download: &Download, run: &str, plan: &RunCache) -> Result<Resolved> {
    let auto = plan.sources.len() > 1;
    fs::create_dir_all(&plan.root)?;
    let mut caches: Vec<Cache> = Vec::new();
    for (i, &source) in plan.sources.iter().enumerate() {
        let cache = Cache::open(&plan.root, source, run, download.extension())?;
        let hit = match source {
            ReadSource::Ena => ena::cached(&cache.dir, run)?,
            ReadSource::Ddbj => ddbj::cached(&cache.dir, run)?,
            ReadSource::Sra => download.cached_sra(&cache.dir, run)?,
            ReadSource::Auto => unreachable!(),
        };
        cache.recheck()?;
        if let Some(hit) = hit {
            for &unused in &plan.sources[i + 1..] {
                if unused != ReadSource::Sra {
                    let dir = unused.dir(&plan.root, run);
                    super::cache::prepare_output_parent(dir.parent().unwrap(), &plan.outputs)?;
                }
            }
            for other in &caches {
                other.recheck()?;
            }
            return Ok(hit);
        }
        caches.push(cache);
    }

    // Inspect every existing record before any provider can replace
    // one, including on a cache miss caused by a missing payload.
    let mut prior = download
        .catalog
        .as_ref()
        .map(|policy| taxonomy::Evidence::read(&plan.root, run, policy.taxid, Some(policy)))
        .transpose()?;
    let (offers, observed) = candidates(caches, download, run, auto)?;
    let mut catalog_taxon = None;
    let mut options = offers.into_iter();
    // Lookups, probes and failed transfers can introduce output aliases
    // outside the caches still locked here, including a hybrid's long run.
    download.recheck_outputs(plan)?;
    while let Some(mut c) = options.next() {
        // Other locked runs stay idle throughout this attempt. A change to
        // any of them is a local failure, even if we never try that source.
        let recheck = |active: &Cache| -> Result<()> {
            active.recheck()?;
            for other in options.as_slice() {
                other.cache.recheck()?;
            }
            Ok(())
        };
        recheck(&c.cache)?;
        if let (Some(policy), Some(records)) = (&download.catalog, &mut prior) {
            // Even a failed transfer can leave resumable bytes or a
            // verified first mate. Bind them to all discovery observations
            // before starting, including when switching providers.
            records.record_identity(&plan.root, &mut c.cache, run, policy)?;
            if catalog_taxon.is_none() && (observed.is_some() || records.has_taxon) {
                let code = if records.has_code {
                    None
                } else {
                    let code = taxonomy::catalog_code(run, policy)?;
                    download.recheck_outputs(plan)?;
                    recheck(&c.cache)?;
                    records.record_identity(&plan.root, &mut c.cache, run, policy)?;
                    code
                };
                catalog_taxon = Some((policy, code));
            }
        }
        let source = c.cache.source;
        if auto {
            let reason = if c.verified() {
                "verified against current metadata".to_owned()
            } else if let Some(t) = c.seconds {
                format!("range estimate {t:.2} s")
            } else {
                "available without estimate".to_owned()
            };
            eprintln!(
                "mintx: {run} choosing {} ({reason}, {} partial bytes)",
                source.label(),
                c.saved()
            );
        }
        let evidence = prior.as_ref().map(|records| {
            move |active: &mut Cache| {
                recheck(active)?;
                records.verify()?;
                if let Some((policy, code)) = catalog_taxon {
                    taxonomy::publish_catalog(active, run, policy, code)?;
                }
                Ok(())
            }
        });
        let result = c.cache.install(&c.offer, auto, &c.progress, evidence);
        recheck(&c.cache)?;
        if let Err(e) = result {
            if !e.is::<http::Remote>() || options.len() == 0 {
                return Err(e).with_context(|| format!("{} download failed", source.label()));
            }
            download.recheck_outputs(plan)?;
            eprintln!(
                "mintx: {run} {} failed, switching source: {e:#}",
                source.label()
            );
            continue;
        }
        let genetic_code = if download.catalog.is_some() {
            catalog_taxon.and_then(|(_, code)| code)
        } else if !download.workflow_inputs.is_empty() && source != ReadSource::Ena {
            taxonomy::workflow_code(&mut c.cache, run, observed)?
        } else if source == ReadSource::Ena && c.offer.tax_id.is_none() {
            None
        } else {
            taxonomy::genetic_code(&mut c.cache, run, c.offer.tax_id)?
        };
        recheck(&c.cache)?;
        let dir = &c.cache.dir;
        return Ok(Resolved {
            path: dir.join(&c.offer.files[0].0),
            right: c.offer.files.get(1).map(|(name, _)| dir.join(name)),
            genetic_code,
        });
    }
    anyhow::bail!("no available public read source for {run}")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn latency_rate_and_remaining_bytes_can_each_change_the_choice() {
        let sample = |ms, body| http::Sample {
            latency: Duration::from_millis(ms),
            transfer: Duration::from_millis(body),
            bytes: 65536,
            total: 65536 * 100,
            tag: None,
        };
        let cost = |provider: &http::Sample, saved| {
            estimate(provider, [None].into_iter(), &[Progress::Partial(saved)])
        };
        let nearby = sample(10, 4);
        let distant = sample(80, 1);
        assert!(cost(&nearby, 0) < cost(&sample(100, 4), 0));
        assert!(cost(&distant, 0) < cost(&nearby, 0));
        assert!(cost(&nearby, 65536 * 90) < cost(&distant, 0));
        assert!(
            estimate(
                &nearby,
                [None, None].into_iter(),
                &[Progress::Partial(0), Progress::Partial(0)]
            ) > cost(&nearby, 0)
        );
    }

    #[test]
    fn only_a_matching_ddbj_checkpoint_can_outscore_a_faster_source() -> Result<()> {
        use sha2::{Digest, Sha256};

        let run = "DRR016127";
        let name = format!("{run}.fastq.bz2");
        let url = format!("https://ddbj.nig.ac.jp/public/ddbj_database/dra/fastq/DRA001/DRA001688/DRX014496/{name}");
        let tmp = tempfile::tempdir()?;
        let dir = ReadSource::Ddbj.dir(tmp.path(), run);
        drop(Cache::open(tmp.path(), ReadSource::Ddbj, run, "sra")?);
        let path = dir.join(format!(".{name}.part"));
        let marker = path.with_extension("part.resume");
        // A committed 90% prefix with an uncommitted tail. Keep both files
        // intact even when new evidence invalidates the ranking hint.
        let hash = |data: &[u8]| format!("{:x}", Sha256::digest(data));
        let identity = serde_json::to_vec(&serde_json::json!([name, null, null, url]))?;
        let tag = "\"v1\"";
        let fields = serde_json::to_vec(&(hash(&identity), hash(url.as_bytes()), tag, 1000, 900))?;
        let data = vec![42; 950];
        let checksum = Sha256::new()
            .chain_update(&data[..900])
            .chain_update(&fields)
            .finalize();
        let saved = [&checksum[..], &fields].concat();
        fs::write(&path, &data)?;
        fs::write(&marker, &saved)?;

        for (total, fresh, reusable) in [
            (1000, Some(tag), true),
            (1000, Some("\"v2\""), false),
            (1001, Some(tag), false),
            (1000, None, false),
        ] {
            let sample = http::Sample {
                latency: Duration::from_millis(10),
                transfer: Duration::from_millis(4),
                bytes: 100,
                total,
                tag: fresh.map(str::to_owned),
            };
            let competitor = http::Sample {
                transfer: Duration::from_millis(2),
                tag: None,
                ..sample
            };
            let other = estimate(&competitor, [None].into_iter(), &[Progress::Partial(0)]);
            let offer = Offer {
                files: vec![(
                    name.clone(),
                    super::super::Archive {
                        urls: vec![url.clone()],
                        expected: None,
                    },
                )],
                record: vec![],
                tax_id: None,
            };
            let mut cache = Cache::open(tmp.path(), ReadSource::Ddbj, run, "sra")?;
            let progress = cache.track_progress(&offer)?;
            let mut candidate = Candidate {
                cache,
                progress,
                offer,
                pending: None,
                seconds: None,
            };
            assert_eq!(candidate.saved(), 900);
            candidate.observe(&sample, true);
            assert_eq!(candidate.seconds.unwrap() < other, reusable);
            assert_eq!(candidate.saved(), if reusable { 900 } else { 0 });
            candidate.cache.recheck()?;
        }
        assert_eq!(fs::read(path)?, data);
        assert_eq!(fs::read(marker)?, saved);
        Ok(())
    }

    #[test]
    fn md5_sources_rank_only_the_committed_prefix_when_checkpointed() -> Result<()> {
        use sha2::{Digest, Sha256};

        let run = "DRR016127";
        let bytes = vec![42; 1000];
        let md5 = format!("{:x}", md5::compute(&bytes));
        let sample = http::Sample {
            latency: Duration::from_millis(10),
            transfer: Duration::from_millis(4),
            bytes: 100,
            total: 1000,
            tag: None,
        };
        let cost = |state: &Progress| {
            estimate(
                &sample,
                [Some(1000)].into_iter(),
                std::slice::from_ref(state),
            )
        };
        let competitor = cost(&Progress::Partial(500));
        for (source, suffix) in [(ReadSource::Ena, "fastq.gz"), (ReadSource::Sra, "sra")] {
            let name = format!("{run}.{suffix}");
            let url = "https://example.invalid/reads";
            let offer = Offer {
                files: vec![(
                    name.clone(),
                    super::super::Archive {
                        urls: vec![url.into()],
                        expected: Some((1000, md5.clone())),
                    },
                )],
                record: vec![],
                tax_id: None,
            };
            let root = tempfile::tempdir()?;
            let dir = source.dir(root.path(), run);
            drop(Cache::open(root.path(), source, run, "sra")?);
            let path = dir.join(format!(".{name}.1000-{md5}.part"));
            let marker = path.with_extension("part.resume");
            let hash = |data: &[u8]| format!("{:x}", Sha256::digest(data));
            let id = hash(&serde_json::to_vec(&serde_json::json!([
                name, 1000, md5, null
            ]))?);
            for (len, offset, credit) in [
                (900, None, 900),      // legacy partial
                (900, Some(200), 200), // uncommitted tail
                (900, Some(800), 800),
                (900, Some(950), 0),     // cannot restore this checkpoint
                (1000, Some(200), 1000), // full partial gets MD5 verification
            ] {
                fs::write(&path, &bytes[..len])?;
                if let Some(n) = offset {
                    let fields = serde_json::to_vec(&(
                        id.as_str(),
                        hash(url.as_bytes()),
                        None::<String>,
                        1000,
                        n,
                    ))?;
                    let check = Sha256::new()
                        .chain_update(&bytes[..n])
                        .chain_update(&fields)
                        .finalize();
                    fs::write(&marker, [&check[..], &fields].concat())?;
                }
                let mut cache = Cache::open(root.path(), source, run, "sra")?;
                let progress = cache.track_progress(&offer)?;
                assert_eq!(progress[0].bytes(), credit, "{source:?} {offset:?}");
                assert_eq!(cost(&progress[0]) < competitor, credit > 500);
                assert_eq!(fs::read(&path)?, bytes[..len]);
                cache.recheck()?;
            }
        }
        Ok(())
    }

    #[test]
    fn only_a_matching_ena_mate_tips_the_choice_between_two_viable_probes() -> Result<()> {
        let run = "DRR016127";
        const SAMPLE: usize = 64 << 10;
        let bytes = vec![b'a'; 10 * SAMPLE];
        let size = bytes.len() as u64;
        let md5 = format!("{:x}", md5::compute(&bytes));
        let files = [1, 2].map(|n| {
            let name = format!("{run}_{n}.fastq.gz");
            let archive = super::super::Archive {
                urls: vec![format!("https://ftp.sra.ebi.ac.uk/{name}")],
                expected: Some((size, md5.clone())),
            };
            (name, archive)
        });
        let offer = Offer {
            files: files.into(),
            record: vec![],
            tax_id: None,
        };
        let ena = http::Sample {
            latency: Duration::from_millis(10),
            transfer: Duration::from_millis(4),
            bytes: SAMPLE as u64,
            total: size,
            tag: None,
        };
        let ddbj = http::Sample {
            total: 14 * SAMPLE as u64,
            tag: None,
            ..ena
        };
        let competing = estimate(&ddbj, [None].into_iter(), &[Progress::Partial(0)]);
        for valid in [false, true] {
            let root = tempfile::tempdir()?;
            let dir = ReadSource::Ena.dir(root.path(), run);
            drop(Cache::open(root.path(), ReadSource::Ena, run, "sra")?);
            let mut first = bytes.clone();
            if !valid {
                first[0] ^= 1;
            }
            fs::write(dir.join(&offer.files[0].0), first)?;
            let partial = format!(".{run}_2.fastq.gz.{size}-{md5}.part");
            fs::write(dir.join(partial), &bytes[..4 * SAMPLE])?;
            if valid {
                // An old partial for mate 1 must not count a second time.
                let stale = format!(".{run}_1.fastq.gz.{size}-{md5}.part");
                fs::write(dir.join(stale), &bytes[..SAMPLE])?;
            }
            let mut cache = Cache::open(root.path(), ReadSource::Ena, run, "sra")?;
            let progress = cache.track_progress(&offer)?;
            let sizes = offer
                .files
                .iter()
                .map(|(_, f)| f.expected.as_ref().map(|e| e.0));
            let seconds = estimate(&ena, sizes, &progress);
            assert_eq!(seconds < competing, valid);
            assert_eq!(progress[0].bytes(), if valid { size } else { 0 });
            assert_eq!(progress[1].bytes(), 4 * SAMPLE as u64);
        }
        Ok(())
    }
}
