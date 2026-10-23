mod frozen;

use frozen::FrozenObservedEdgeIndex;
use mintx_cdbg::{BidirectedGraph, GraphOptions, ObservedEdgeIndex};
use mintx_kmer::{for_each_canonical_kmer, KmerCount, Spectrum};
use std::{collections::BTreeMap, hint::black_box, time::Instant};

#[repr(C)]
struct Timespec {
    seconds: i64,
    nanoseconds: i64,
}
unsafe extern "C" {
    fn clock_gettime(clock_id: i32, value: *mut Timespec) -> i32;
}
fn process_cpu() -> f64 {
    let mut value = Timespec {
        seconds: 0,
        nanoseconds: 0,
    };
    #[cfg(target_os = "macos")]
    let clock_id = 12;
    #[cfg(not(target_os = "macos"))]
    let clock_id = 2;
    assert_eq!(unsafe { clock_gettime(clock_id, &mut value) }, 0);
    value.seconds as f64 + value.nanoseconds as f64 * 1e-9
}

fn digest(masks: &[[u8; 2]]) -> u64 {
    masks.iter().flatten().fold(0xcbf29ce484222325, |hash, &b| {
        (hash ^ u64::from(b)).wrapping_mul(0x100000001b3)
    })
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let workload = &args[2];
    let variant = &args[3];
    let rounds: usize = args[4].parse().unwrap();
    let raw: Vec<Vec<u8>> = std::fs::read_to_string(&args[1])
        .unwrap()
        .lines()
        .map(|line| line.as_bytes().to_vec())
        .collect();
    let k = if workload.ends_with("k63") { 63 } else { 31 };
    let mut counts = BTreeMap::<u128, u32>::new();
    for sequence in &raw {
        for_each_canonical_kmer(sequence, k, |_, word| {
            *counts.entry(word.bits).or_default() += 1
        });
    }
    let entries = counts
        .into_iter()
        .enumerate()
        .filter_map(|(i, (bits, count))| {
            if workload.contains("empty") || workload.contains("sparse") && i % 5 != 0 {
                None
            } else {
                Some(KmerCount {
                    bits,
                    count,
                    quality_sum: u64::from(count) * 40,
                    anchor_count: 0,
                })
            }
        })
        .collect();
    let graph = BidirectedGraph::from_spectrum(
        &Spectrum {
            entries,
            ..Spectrum::default()
        },
        k,
        GraphOptions::default(),
    )
    .unwrap();
    let inputs: Vec<Vec<u8>> = raw
        .into_iter()
        .map(|mut sequence| {
            if workload.contains("n-rich") {
                for i in (36..sequence.len()).step_by(37) {
                    sequence[i] = b'N';
                }
            } else if workload.contains("singletons") {
                sequence.truncate(k);
                let first = sequence.clone();
                sequence.push(b'N');
                sequence.extend_from_slice(&first);
            }
            sequence
        })
        .collect();
    // Exact operation counts depend only on valid-window offsets. Each maximal
    // adjacent run of L>=2 windows needs 2*(L-1) old vs L cached lookups.
    let mut old_lookups = 0usize;
    let mut new_lookups = 0usize;
    for sequence in &inputs {
        let mut previous = None;
        let mut run_length = 0;
        for_each_canonical_kmer(sequence, k, |offset, _| {
            if previous == Some(offset.wrapping_sub(1)) {
                old_lookups += 2;
                new_lookups += if run_length == 1 { 2 } else { 1 };
                run_length += 1;
            } else {
                run_length = 1;
            }
            previous = Some(offset);
        });
    }
    let (wall, cpu, masks, memory) = if variant == "old" {
        let mut observed = FrozenObservedEdgeIndex::new(&graph).unwrap();
        for sequence in &inputs {
            observed.ingest(black_box(sequence));
        }
        let cpu = process_cpu();
        let start = Instant::now();
        for _ in 0..rounds {
            for sequence in &inputs {
                black_box(&mut observed).ingest(black_box(sequence));
            }
        }
        let wall = start.elapsed().as_secs_f64();
        let cpu = process_cpu() - cpu;
        let memory = observed.memory_bytes();
        (wall, cpu, observed.into_masks(), memory)
    } else if variant == "new" {
        let mut observed = ObservedEdgeIndex::new(&graph).unwrap();
        for sequence in &inputs {
            observed.ingest(black_box(sequence));
        }
        let cpu = process_cpu();
        let start = Instant::now();
        for _ in 0..rounds {
            for sequence in &inputs {
                black_box(&mut observed).ingest(black_box(sequence));
            }
        }
        let wall = start.elapsed().as_secs_f64();
        let cpu = process_cpu() - cpu;
        let memory = observed.memory_bytes();
        (wall, cpu, observed.into_masks(), memory)
    } else {
        panic!("variant must be old/new");
    };
    println!("{{\"workload\":\"{workload}\",\"variant\":\"{variant}\",\"rounds\":{rounds},\"reads\":{},\"nodes\":{},\"wall_s\":{wall:.9},\"cpu_s\":{cpu:.9},\"digest\":\"{:016x}\",\"index_bytes\":{memory},\"old_lookups_per_pass\":{old_lookups},\"new_lookups_per_pass\":{new_lookups}}}", inputs.len(), graph.nodes.len(), digest(&masks));
}
