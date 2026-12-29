//! Standalone paired probe. See docs/perf_syncmer_2026-12-29.md for the driver.
use mintx_kmer::{
    for_each_closed_syncmer, visit_closed_syncmers_until, ClosedSyncmerConfig, SeedOccurrence,
};
use std::hint::black_box;
use std::time::Instant;

const READS: usize = 2_048;

fn reads(len: usize, case: &str) -> Vec<u8> {
    let mut state = 29_u64;
    let mut data = vec![0; READS * len];
    for (i, read) in data.chunks_exact_mut(len).enumerate() {
        for base in &mut *read {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1);
            *base = b"ACGT"[(state >> 62) as usize];
        }
        match case {
            "restart" => read[len / 2 - 8 + i % 17] = b'N',
            "ties" => read.fill(b"ACGT"[i % 4]),
            "clean" | "first" => {}
            _ => unreachable!(),
        }
    }
    data
}

fn scan(data: &[u8], len: usize, config: ClosedSyncmerConfig, first: bool) -> (usize, u64) {
    let mut count = 0;
    let mut digest = 0_u64;
    for (i, read) in data.chunks_exact(len).enumerate() {
        let mut record = |seed: SeedOccurrence, forward: bool| {
            // All tested keys fit in 62 bits. Absolute position includes read identity.
            let key = u64::try_from(seed.key.bits()).unwrap();
            let pos = (i * len + seed.position) as u64;
            digest = (digest.rotate_left(17) ^ key).wrapping_mul(0x9e37_79b9_7f4a_7c15)
                ^ (pos << 1 | u64::from(forward));
            count += 1;
        };
        if first {
            visit_closed_syncmers_until(read, config, |seed, forward| {
                record(seed, forward);
                true
            });
        } else {
            for_each_closed_syncmer(read, config, record);
        }
    }
    (count, digest)
}

fn main() {
    println!("k/s length case seeds digest median_ns");
    for len in [100, 150] {
        for case in ["clean", "first", "restart", "ties"] {
            let data = reads(len, case);
            for (k, s) in [(25, 17), (31, 23), (25, 11)] {
                let config = ClosedSyncmerConfig { k, s };
                let run = || scan(black_box(&data), len, config, case == "first");
                let (count, digest) = run();
                // Short batches limit the effect of preemption on the median.
                let mut samples = [0; 15];
                for ns in &mut samples {
                    let start = Instant::now();
                    let result = black_box(run());
                    *ns = start.elapsed().as_nanos();
                    assert_eq!(result, (count, digest));
                }
                samples.sort_unstable();
                let ns = samples[samples.len() / 2];
                println!("{k}/{s} {len} {case} {count} {digest:016x} {ns}");
            }
        }
    }
}
