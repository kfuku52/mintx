use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{bail, Context, Result};
use clap::Args;

use crate::{dna, fastx};

#[derive(Args, Debug)]
pub struct HighKArgs {
    /// Left/single-end FASTA or FASTQ input.
    #[arg(short = '1', long)]
    pub left: PathBuf,

    /// Right paired-end FASTA or FASTQ input.
    #[arg(short = '2', long)]
    pub right: Option<PathBuf>,

    /// Reverse-complement left reads before high-k counting.
    #[arg(long)]
    pub revcomp_left: bool,

    /// Reverse-complement right reads before high-k counting.
    #[arg(long)]
    pub revcomp_right: bool,

    /// Wide k-mer length. Values through 63 fit the u128 backend.
    #[arg(short = 'k', long, default_value_t = 49)]
    pub k: usize,

    /// Minimum directed k-mer count retained in the graph.
    #[arg(short = 'm', long, default_value_t = 2)]
    pub min_count: u32,

    /// Minimum high-k unitig length written to FASTA.
    #[arg(long, default_value_t = 200)]
    pub min_len: usize,

    /// Output FASTA path.
    #[arg(short = 'o', long)]
    pub output: PathBuf,

    /// Optional key/value TSV report.
    #[arg(long)]
    pub report: Option<PathBuf>,

    /// Optional FASTA of read-threaded paths through the high-k unitig graph.
    #[arg(long)]
    pub paths_output: Option<PathBuf>,

    /// Minimum reads supporting a directed unitig transition.
    #[arg(long, default_value_t = 2)]
    pub path_min_transition_support: u32,

    /// Minimum support divided by the strongest competing incoming and outgoing transition.
    #[arg(long, default_value_t = 0.0)]
    pub path_min_transition_fraction: f64,

    /// Maximum unitig edges in one materialized high-k path.
    #[arg(long, default_value_t = 64)]
    pub path_max_edges: usize,

    /// Maximum materialized high-k paths. Zero disables the cap.
    #[arg(long, default_value_t = 100_000)]
    pub path_max_paths: usize,

    /// Project paired-read links through unique bounded high-k graph paths.
    #[arg(long)]
    pub path_paired_bridges: bool,

    /// Minimum identical unitig-anchor pairs supporting a paired graph bridge.
    #[arg(long, default_value_t = 1)]
    pub path_pair_min_support: u32,

    /// Maximum graph edges between paired unitig anchors.
    #[arg(long, default_value_t = 16)]
    pub path_pair_max_edges: usize,

    /// Maximum assembled bases between paired unitig anchors.
    #[arg(long, default_value_t = 700)]
    pub path_pair_max_bases: usize,
}

#[derive(Debug, Clone)]
struct WideSolidKmers {
    entries: Vec<(u128, u32)>,
}

impl WideSolidKmers {
    fn len(&self) -> usize {
        self.entries.len()
    }

    fn lookup(&self, kmer: u128) -> Option<usize> {
        self.entries
            .binary_search_by_key(&kmer, |&(entry, _)| entry)
            .ok()
    }

    fn contains(&self, kmer: u128) -> bool {
        self.lookup(kmer).is_some()
    }

    fn count(&self, kmer: u128) -> u32 {
        self.lookup(kmer)
            .map(|index| self.entries[index].1)
            .unwrap_or(0)
    }
}

#[derive(Debug, Clone)]
struct HighKUnitig {
    sequence: Vec<u8>,
    kmers: usize,
    mean_coverage: f64,
}

#[derive(Debug, Default, Clone, Copy)]
struct CountStats {
    reads: usize,
    bases: usize,
    observed_kmers: usize,
    distinct_kmers: usize,
}

pub fn run(args: HighKArgs) -> Result<()> {
    validate_args(&args)?;
    mintx_io::paths::validate_paths(
        &[
            ("left input", Some(&args.left)),
            ("right input", args.right.as_deref()),
        ],
        &[
            ("unitigs", Some(&args.output)),
            ("paths", args.paths_output.as_deref()),
            ("report", args.report.as_deref()),
        ],
        None,
    )?;
    let started = Instant::now();
    let (solid, count_stats) = count_solid_kmers(&args)?;
    let count_ms = started.elapsed().as_millis();

    let build_started = Instant::now();
    let graph_min_len = if args.paths_output.is_some() {
        args.k
    } else {
        args.min_len
    };
    let unitigs = build_unitigs(&solid, args.k, graph_min_len);
    let build_ms = build_started.elapsed().as_millis();
    let emitted_unitigs = unitigs
        .iter()
        .filter(|unitig| unitig.sequence.len() >= args.min_len)
        .cloned()
        .collect::<Vec<_>>();
    write_unitigs(&args.output, &emitted_unitigs, args.k)?;

    let path_started = Instant::now();
    let (transition_count, path_count) = if let Some(path) = &args.paths_output {
        let unique_index = build_unique_unitig_index(&unitigs, args.k);
        let mut transitions = count_read_transitions(&args, &unitigs, &unique_index)?;
        if args.path_paired_bridges {
            let topology = build_unitig_topology(&unitigs, args.k);
            let pair_links = count_pair_links(&args, &unique_index)?;
            let paired_edges = project_pair_links_to_edges(
                &unitigs,
                &topology,
                &pair_links,
                args.k,
                args.path_pair_min_support,
                args.path_pair_max_edges,
                args.path_pair_max_bases,
            );
            for (edge, support) in paired_edges {
                transitions
                    .entry(edge)
                    .and_modify(|value| *value = value.saturating_add(support))
                    .or_insert(support);
            }
        }
        let paths = materialize_supported_paths(
            &unitigs,
            &transitions,
            args.k,
            args.min_len,
            args.path_min_transition_support,
            args.path_min_transition_fraction,
            args.path_max_edges,
            args.path_max_paths,
        );
        write_path_sequences(path, &paths, args.k)?;
        (transitions.len(), paths.len())
    } else {
        (0, 0)
    };
    let path_ms = path_started.elapsed().as_millis();
    let total_ms = started.elapsed().as_millis();

    if let Some(report) = &args.report {
        let mut writer = BufWriter::new(
            File::create(report)
                .with_context(|| format!("failed to create {}", report.display()))?,
        );
        writeln!(writer, "metric\tvalue")?;
        writeln!(writer, "k\t{}", args.k)?;
        writeln!(writer, "min_count\t{}", args.min_count)?;
        writeln!(writer, "min_len\t{}", args.min_len)?;
        writeln!(
            writer,
            "path_min_transition_support\t{}",
            args.path_min_transition_support
        )?;
        writeln!(
            writer,
            "path_min_transition_fraction\t{:.6}",
            args.path_min_transition_fraction
        )?;
        writeln!(writer, "path_paired_bridges\t{}", args.path_paired_bridges)?;
        writeln!(
            writer,
            "path_pair_min_support\t{}",
            args.path_pair_min_support
        )?;
        writeln!(writer, "path_pair_max_edges\t{}", args.path_pair_max_edges)?;
        writeln!(writer, "path_pair_max_bases\t{}", args.path_pair_max_bases)?;
        writeln!(writer, "reads\t{}", count_stats.reads)?;
        writeln!(writer, "read_bases\t{}", count_stats.bases)?;
        writeln!(writer, "observed_kmers\t{}", count_stats.observed_kmers)?;
        writeln!(writer, "distinct_kmers\t{}", count_stats.distinct_kmers)?;
        writeln!(writer, "solid_kmers\t{}", solid.len())?;
        writeln!(writer, "graph_unitigs\t{}", unitigs.len())?;
        writeln!(writer, "unitigs\t{}", emitted_unitigs.len())?;
        writeln!(
            writer,
            "unitig_bases\t{}",
            emitted_unitigs
                .iter()
                .map(|unitig| unitig.sequence.len())
                .sum::<usize>()
        )?;
        writeln!(writer, "count_ms\t{count_ms}")?;
        writeln!(writer, "build_ms\t{build_ms}")?;
        writeln!(writer, "path_transitions\t{transition_count}")?;
        writeln!(writer, "paths\t{path_count}")?;
        writeln!(writer, "path_ms\t{path_ms}")?;
        writeln!(writer, "total_ms\t{total_ms}")?;
        writer.flush()?;
    }

    eprintln!(
        "mintx: high-k k={} reads={} distinct_kmers={} solid_kmers={} unitigs={} total_ms={}",
        args.k,
        count_stats.reads,
        count_stats.distinct_kmers,
        solid.len(),
        emitted_unitigs.len(),
        total_ms
    );
    Ok(())
}

fn validate_args(args: &HighKArgs) -> Result<()> {
    if !(3..=63).contains(&args.k) {
        bail!("--k must be in 3..=63 for the u128 high-k backend");
    }
    if args.min_count == 0 {
        bail!("--min-count must be positive");
    }
    if args.min_len < args.k {
        bail!("--min-len must be at least --k");
    }
    if args.path_min_transition_support == 0 {
        bail!("--path-min-transition-support must be positive");
    }
    if !(0.0..=1.0).contains(&args.path_min_transition_fraction) {
        bail!("--path-min-transition-fraction must be in [0, 1]");
    }
    if args.path_max_edges == 0 {
        bail!("--path-max-edges must be positive");
    }
    if args.path_pair_min_support == 0 {
        bail!("--path-pair-min-support must be positive");
    }
    if args.path_pair_max_edges == 0 {
        bail!("--path-pair-max-edges must be positive");
    }
    if args.path_pair_max_bases < args.k {
        bail!("--path-pair-max-bases must be at least --k");
    }
    Ok(())
}

fn count_solid_kmers(args: &HighKArgs) -> Result<(WideSolidKmers, CountStats)> {
    let mut observed = Vec::<u128>::new();
    let mut stats = CountStats::default();
    append_path_kmers(
        &args.left,
        args.revcomp_left,
        args.k,
        &mut observed,
        &mut stats,
    )?;
    if let Some(right) = &args.right {
        append_path_kmers(right, args.revcomp_right, args.k, &mut observed, &mut stats)?;
    }
    stats.observed_kmers = observed.len();
    observed.sort_unstable();

    let mut entries = Vec::new();
    let mut index = 0_usize;
    while index < observed.len() {
        let kmer = observed[index];
        let mut end = index + 1;
        while end < observed.len() && observed[end] == kmer {
            end += 1;
        }
        let count = u32::try_from(end - index).unwrap_or(u32::MAX);
        if count >= args.min_count {
            entries.push((kmer, count));
        }
        index = end;
    }
    stats.distinct_kmers = if observed.is_empty() {
        0
    } else {
        observed
            .windows(2)
            .filter(|pair| pair[0] != pair[1])
            .count()
            + 1
    };
    drop(observed);
    entries.shrink_to_fit();
    Ok((WideSolidKmers { entries }, stats))
}

fn append_path_kmers(
    path: &PathBuf,
    revcomp: bool,
    k: usize,
    observed: &mut Vec<u128>,
    stats: &mut CountStats,
) -> Result<()> {
    let input_stats = fastx::for_each_sequence(std::slice::from_ref(path), |sequence| {
        if revcomp {
            let oriented = dna::revcomp(sequence);
            scan_kmers(&oriented, k, |kmer| observed.push(kmer));
        } else {
            scan_kmers(sequence, k, |kmer| observed.push(kmer));
        }
        Ok(())
    })?;
    stats.reads += input_stats.records;
    stats.bases += input_stats.bases;
    Ok(())
}

fn scan_kmers<F>(sequence: &[u8], k: usize, mut observe: F)
where
    F: FnMut(u128),
{
    if sequence.len() < k {
        return;
    }
    let mask = wide_mask(k);
    let mut current = 0_u128;
    let mut valid = 0_usize;
    for &base in sequence {
        let Some(bits) = dna::enc_base(base) else {
            current = 0;
            valid = 0;
            continue;
        };
        current = ((current << 2) & mask) | bits as u128;
        valid = valid.saturating_add(1).min(k);
        if valid == k {
            observe(current);
        }
    }
}

fn wide_mask(k: usize) -> u128 {
    (1_u128 << (2 * k)) - 1
}

fn successor(kmer: u128, k: usize, base: u128) -> u128 {
    ((kmer << 2) & wide_mask(k)) | base
}

fn predecessor(kmer: u128, k: usize, base: u128) -> u128 {
    (base << (2 * (k - 1))) | (kmer >> 2)
}

fn out_neighbors(solid: &WideSolidKmers, kmer: u128, k: usize) -> Vec<u128> {
    (0_u128..4)
        .map(|base| successor(kmer, k, base))
        .filter(|candidate| solid.contains(*candidate))
        .collect()
}

fn in_degree(solid: &WideSolidKmers, kmer: u128, k: usize) -> usize {
    (0_u128..4)
        .map(|base| predecessor(kmer, k, base))
        .filter(|candidate| solid.contains(*candidate))
        .count()
}

fn build_unitigs(solid: &WideSolidKmers, k: usize, min_len: usize) -> Vec<HighKUnitig> {
    let mut unitigs = Vec::new();
    let mut visited = vec![0_u8; solid.len()];

    for &(node, _) in &solid.entries {
        let outgoing = out_neighbors(solid, node, k);
        let incoming = in_degree(solid, node, k);
        if incoming != 1 || outgoing.len() != 1 {
            for next in outgoing {
                walk_unitig(solid, &mut visited, node, next, k, min_len, &mut unitigs);
            }
        }
    }

    // The second pass emits isolated cycles that contain no branch/start node.
    for &(node, _) in &solid.entries {
        for next in out_neighbors(solid, node, k) {
            if !edge_visited(solid, &visited, node, next) {
                walk_unitig(solid, &mut visited, node, next, k, min_len, &mut unitigs);
            }
        }
    }

    // Preserve a solid isolated k-mer when the requested length permits it.
    if min_len <= k {
        for &(node, count) in &solid.entries {
            if in_degree(solid, node, k) == 0 && out_neighbors(solid, node, k).is_empty() {
                unitigs.push(HighKUnitig {
                    sequence: decode_kmer(node, k),
                    kmers: 1,
                    mean_coverage: count as f64,
                });
            }
        }
    }

    unitigs.sort_by(|left, right| {
        right
            .sequence
            .len()
            .cmp(&left.sequence.len())
            .then_with(|| left.sequence.cmp(&right.sequence))
    });
    unitigs
}

#[allow(clippy::too_many_arguments)]
fn walk_unitig(
    solid: &WideSolidKmers,
    visited: &mut [u8],
    start: u128,
    first_next: u128,
    k: usize,
    min_len: usize,
    unitigs: &mut Vec<HighKUnitig>,
) {
    if !mark_edge(solid, visited, start, first_next) {
        return;
    }
    let mut sequence = decode_kmer(start, k);
    sequence.push(decode_base(first_next));
    let mut coverage_sum = solid.count(start) as u64 + solid.count(first_next) as u64;
    let mut kmer_count = 2_usize;
    let mut current = first_next;

    loop {
        let outgoing = out_neighbors(solid, current, k);
        if in_degree(solid, current, k) != 1 || outgoing.len() != 1 {
            break;
        }
        let next = outgoing[0];
        if !mark_edge(solid, visited, current, next) {
            break;
        }
        sequence.push(decode_base(next));
        coverage_sum = coverage_sum.saturating_add(solid.count(next) as u64);
        kmer_count += 1;
        current = next;
    }

    if sequence.len() >= min_len {
        unitigs.push(HighKUnitig {
            sequence,
            kmers: kmer_count,
            mean_coverage: coverage_sum as f64 / kmer_count as f64,
        });
    }
}

fn edge_visited(solid: &WideSolidKmers, visited: &[u8], from: u128, to: u128) -> bool {
    solid
        .lookup(from)
        .is_some_and(|index| visited[index] & edge_mask(to) != 0)
}

fn mark_edge(solid: &WideSolidKmers, visited: &mut [u8], from: u128, to: u128) -> bool {
    let Some(index) = solid.lookup(from) else {
        return false;
    };
    let mask = edge_mask(to);
    let new = visited[index] & mask == 0;
    visited[index] |= mask;
    new
}

fn edge_mask(to: u128) -> u8 {
    1_u8 << ((to & 3) as u32)
}

fn decode_kmer(mut kmer: u128, k: usize) -> Vec<u8> {
    let mut sequence = vec![b'A'; k];
    for index in (0..k).rev() {
        sequence[index] = decode_base(kmer);
        kmer >>= 2;
    }
    sequence
}

fn decode_base(kmer: u128) -> u8 {
    dna::BASES[(kmer & 3) as usize]
}

#[derive(Debug, Clone)]
struct UniqueUnitigIndex {
    entries: Vec<(u128, usize)>,
}

impl UniqueUnitigIndex {
    fn unitig(&self, kmer: u128) -> Option<usize> {
        self.entries
            .binary_search_by_key(&kmer, |&(entry, _)| entry)
            .ok()
            .map(|index| self.entries[index].1)
    }
}

fn build_unique_unitig_index(unitigs: &[HighKUnitig], k: usize) -> UniqueUnitigIndex {
    let mut postings = Vec::<(u128, usize)>::new();
    for (unitig_index, unitig) in unitigs.iter().enumerate() {
        scan_kmers(&unitig.sequence, k, |kmer| {
            postings.push((kmer, unitig_index))
        });
    }
    postings.sort_unstable();

    let mut entries = Vec::new();
    let mut index = 0_usize;
    while index < postings.len() {
        let kmer = postings[index].0;
        let first_unitig = postings[index].1;
        let mut unique_unitig = Some(first_unitig);
        let mut end = index + 1;
        while end < postings.len() && postings[end].0 == kmer {
            if postings[end].1 != first_unitig {
                unique_unitig = None;
            }
            end += 1;
        }
        if let Some(unitig_index) = unique_unitig {
            entries.push((kmer, unitig_index));
        }
        index = end;
    }
    entries.shrink_to_fit();
    UniqueUnitigIndex { entries }
}

fn count_read_transitions(
    args: &HighKArgs,
    unitigs: &[HighKUnitig],
    index: &UniqueUnitigIndex,
) -> Result<HashMap<(usize, usize), u32>> {
    let mut transitions = HashMap::<(usize, usize), u32>::new();
    append_path_transitions(
        &args.left,
        args.revcomp_left,
        args.k,
        unitigs,
        index,
        &mut transitions,
    )?;
    if let Some(right) = &args.right {
        append_path_transitions(
            right,
            args.revcomp_right,
            args.k,
            unitigs,
            index,
            &mut transitions,
        )?;
    }
    Ok(transitions)
}

fn append_path_transitions(
    path: &PathBuf,
    revcomp: bool,
    k: usize,
    unitigs: &[HighKUnitig],
    index: &UniqueUnitigIndex,
    transitions: &mut HashMap<(usize, usize), u32>,
) -> Result<()> {
    fastx::for_each_sequence(std::slice::from_ref(path), |sequence| {
        if revcomp {
            let oriented = dna::revcomp(sequence);
            observe_sequence_transitions(&oriented, k, unitigs, index, transitions);
        } else {
            observe_sequence_transitions(sequence, k, unitigs, index, transitions);
        }
        Ok(())
    })?;
    Ok(())
}

fn observe_sequence_transitions(
    sequence: &[u8],
    k: usize,
    unitigs: &[HighKUnitig],
    index: &UniqueUnitigIndex,
    transitions: &mut HashMap<(usize, usize), u32>,
) {
    let threaded = thread_sequence(sequence, k, index);
    let mut seen = HashSet::new();
    for pair in threaded.windows(2) {
        let from = pair[0];
        let to = pair[1];
        if from == to
            || !seen.insert((from, to))
            || exact_unitig_overlap(&unitigs[from].sequence, &unitigs[to].sequence, k)
                < k.saturating_sub(1)
        {
            continue;
        }
        transitions
            .entry((from, to))
            .and_modify(|count| *count = count.saturating_add(1))
            .or_insert(1);
    }
}

fn thread_sequence(sequence: &[u8], k: usize, index: &UniqueUnitigIndex) -> Vec<usize> {
    let mut threaded = Vec::<usize>::new();
    scan_kmers(sequence, k, |kmer| {
        if let Some(unitig_index) = index.unitig(kmer) {
            if threaded.last() != Some(&unitig_index) {
                threaded.push(unitig_index);
            }
        }
    });
    threaded
}

fn count_pair_links(
    args: &HighKArgs,
    index: &UniqueUnitigIndex,
) -> Result<HashMap<(usize, usize), u32>> {
    let Some(right_path) = &args.right else {
        return Ok(HashMap::new());
    };
    let mut left_reader = fastx::FastxReader::from_path(&args.left)?;
    let mut right_reader = fastx::FastxReader::from_path(right_path)?;
    let mut left = Vec::new();
    let mut right = Vec::new();
    let mut links = HashMap::<(usize, usize), u32>::new();
    while left_reader.next_pair_into(Some(&mut right_reader), &mut left, &mut right)? {
        let oriented_left;
        let oriented_right;
        let left_sequence = if args.revcomp_left {
            oriented_left = dna::revcomp(&left);
            oriented_left.as_slice()
        } else {
            left.as_slice()
        };
        let right_sequence = if args.revcomp_right {
            oriented_right = dna::revcomp(&right);
            oriented_right.as_slice()
        } else {
            right.as_slice()
        };
        let left_thread = thread_sequence(left_sequence, args.k, index);
        let right_thread = thread_sequence(right_sequence, args.k, index);
        let (Some(&source), Some(&target)) = (left_thread.last(), right_thread.first()) else {
            continue;
        };
        if source == target {
            continue;
        }
        links
            .entry((source, target))
            .and_modify(|support| *support = support.saturating_add(1))
            .or_insert(1);
    }
    Ok(links)
}

fn build_unitig_topology(unitigs: &[HighKUnitig], k: usize) -> Vec<Vec<usize>> {
    let mut starts = HashMap::<u128, Vec<usize>>::new();
    for (index, unitig) in unitigs.iter().enumerate() {
        if let Some(first) = encode_wide_kmer(&unitig.sequence[..k]) {
            starts.entry(first).or_default().push(index);
        }
    }
    let mut topology = vec![Vec::new(); unitigs.len()];
    for (index, unitig) in unitigs.iter().enumerate() {
        let Some(last) = encode_wide_kmer(&unitig.sequence[unitig.sequence.len() - k..]) else {
            continue;
        };
        for &target in starts.get(&last).into_iter().flatten() {
            if target != index {
                topology[index].push(target);
            }
        }
        topology[index].sort_unstable();
        topology[index].dedup();
    }
    topology
}

fn encode_wide_kmer(sequence: &[u8]) -> Option<u128> {
    let mut kmer = 0_u128;
    for &base in sequence {
        kmer = (kmer << 2) | dna::enc_base(base)? as u128;
    }
    Some(kmer)
}

fn project_pair_links_to_edges(
    unitigs: &[HighKUnitig],
    topology: &[Vec<usize>],
    pair_links: &HashMap<(usize, usize), u32>,
    k: usize,
    min_support: u32,
    max_edges: usize,
    max_bases: usize,
) -> HashMap<(usize, usize), u32> {
    let mut projected = HashMap::<(usize, usize), u32>::new();
    for (&(source, target), &support) in pair_links {
        if support < min_support {
            continue;
        }
        let mut paths = Vec::new();
        let mut current = vec![source];
        find_bounded_paths(
            source,
            target,
            unitigs,
            topology,
            k,
            max_edges,
            max_bases,
            &mut current,
            0,
            &mut paths,
            2,
        );
        if paths.len() != 1 {
            continue;
        }
        for edge in paths[0].windows(2) {
            projected
                .entry((edge[0], edge[1]))
                .and_modify(|value| *value = value.saturating_add(support))
                .or_insert(support);
        }
    }
    projected
}

#[allow(clippy::too_many_arguments)]
fn find_bounded_paths(
    node: usize,
    target: usize,
    unitigs: &[HighKUnitig],
    topology: &[Vec<usize>],
    k: usize,
    max_edges: usize,
    max_bases: usize,
    current: &mut Vec<usize>,
    current_bases: usize,
    output: &mut Vec<Vec<usize>>,
    output_cap: usize,
) {
    if output.len() >= output_cap || current.len().saturating_sub(1) >= max_edges {
        return;
    }
    for &next in &topology[node] {
        if current.contains(&next) {
            continue;
        }
        let next_bases = current_bases.saturating_add(unitigs[next].sequence.len() - k);
        if next_bases > max_bases {
            continue;
        }
        current.push(next);
        if next == target {
            output.push(current.clone());
        } else {
            find_bounded_paths(
                next, target, unitigs, topology, k, max_edges, max_bases, current, next_bases,
                output, output_cap,
            );
        }
        current.pop();
        if output.len() >= output_cap {
            break;
        }
    }
}

fn exact_unitig_overlap(left: &[u8], right: &[u8], k: usize) -> usize {
    let maximum = left.len().min(right.len()).min(k);
    let minimum = k.saturating_sub(1);
    for overlap in (minimum..=maximum).rev() {
        if left[left.len() - overlap..] == right[..overlap] {
            return overlap;
        }
    }
    0
}

fn materialize_supported_paths(
    unitigs: &[HighKUnitig],
    transitions: &HashMap<(usize, usize), u32>,
    k: usize,
    min_len: usize,
    min_support: u32,
    min_fraction: f64,
    max_edges: usize,
    max_paths: usize,
) -> Vec<Vec<u8>> {
    let mut outgoing = vec![Vec::<(usize, u32)>::new(); unitigs.len()];
    let mut indegree = vec![0_usize; unitigs.len()];
    let mut strongest_outgoing = vec![0_u32; unitigs.len()];
    let mut strongest_incoming = vec![0_u32; unitigs.len()];
    for (&(from, to), &support) in transitions {
        strongest_outgoing[from] = strongest_outgoing[from].max(support);
        strongest_incoming[to] = strongest_incoming[to].max(support);
    }
    for (&(from, to), &support) in transitions {
        let outgoing_fraction = if strongest_outgoing[from] == 0 {
            0.0
        } else {
            support as f64 / strongest_outgoing[from] as f64
        };
        let incoming_fraction = if strongest_incoming[to] == 0 {
            0.0
        } else {
            support as f64 / strongest_incoming[to] as f64
        };
        if support < min_support
            || outgoing_fraction < min_fraction
            || incoming_fraction < min_fraction
        {
            continue;
        }
        outgoing[from].push((to, support));
        indegree[to] += 1;
    }
    for edges in &mut outgoing {
        edges.sort_unstable_by(|left, right| {
            right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
        });
    }

    let mut starts = (0..unitigs.len())
        .filter(|&index| !outgoing[index].is_empty() && indegree[index] == 0)
        .collect::<Vec<_>>();
    if starts.is_empty() {
        starts.extend((0..unitigs.len()).filter(|&index| !outgoing[index].is_empty()));
    }
    starts.sort_unstable_by(|&left, &right| {
        unitigs[right]
            .sequence
            .len()
            .cmp(&unitigs[left].sequence.len())
            .then_with(|| left.cmp(&right))
    });

    let mut paths = Vec::<Vec<usize>>::new();
    for start in starts {
        let mut current = vec![start];
        enumerate_paths(
            start,
            &outgoing,
            max_edges,
            max_paths,
            &mut current,
            &mut paths,
        );
        if max_paths > 0 && paths.len() >= max_paths {
            break;
        }
    }

    let mut sequences = Vec::new();
    let mut seen = HashSet::<Vec<u8>>::new();
    for path in paths {
        let Some(sequence) = materialize_path(&path, unitigs, k) else {
            continue;
        };
        if sequence.len() >= min_len && seen.insert(sequence.clone()) {
            sequences.push(sequence);
        }
    }
    sequences.sort_by(|left, right| right.len().cmp(&left.len()).then_with(|| left.cmp(right)));
    sequences
}

fn enumerate_paths(
    node: usize,
    outgoing: &[Vec<(usize, u32)>],
    max_edges: usize,
    max_paths: usize,
    current: &mut Vec<usize>,
    output: &mut Vec<Vec<usize>>,
) {
    if (max_paths > 0 && output.len() >= max_paths)
        || current.len().saturating_sub(1) >= max_edges
        || outgoing[node].is_empty()
    {
        if current.len() >= 2 {
            output.push(current.clone());
        }
        return;
    }
    let mut extended = false;
    for &(next, _) in &outgoing[node] {
        if current.contains(&next) {
            continue;
        }
        extended = true;
        current.push(next);
        enumerate_paths(next, outgoing, max_edges, max_paths, current, output);
        current.pop();
        if max_paths > 0 && output.len() >= max_paths {
            break;
        }
    }
    if !extended && current.len() >= 2 {
        output.push(current.clone());
    }
}

fn materialize_path(path: &[usize], unitigs: &[HighKUnitig], k: usize) -> Option<Vec<u8>> {
    let mut sequence = unitigs[path[0]].sequence.clone();
    for &unitig_index in &path[1..] {
        let next = &unitigs[unitig_index].sequence;
        let overlap = exact_unitig_overlap(&sequence, next, k);
        if overlap < k.saturating_sub(1) {
            return None;
        }
        sequence.extend_from_slice(&next[overlap..]);
    }
    Some(sequence)
}

fn write_path_sequences(path: &PathBuf, sequences: &[Vec<u8>], k: usize) -> Result<()> {
    let mut writer = BufWriter::new(
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?,
    );
    for (index, sequence) in sequences.iter().enumerate() {
        writeln!(
            writer,
            ">mintx_highk_path_{} k={} len={}",
            index + 1,
            k,
            sequence.len()
        )?;
        for chunk in sequence.chunks(80) {
            writer.write_all(chunk)?;
            writer.write_all(b"\n")?;
        }
    }
    writer.flush()?;
    Ok(())
}

fn write_unitigs(path: &PathBuf, unitigs: &[HighKUnitig], k: usize) -> Result<()> {
    let mut writer = BufWriter::new(
        File::create(path).with_context(|| format!("failed to create {}", path.display()))?,
    );
    for (index, unitig) in unitigs.iter().enumerate() {
        writeln!(
            writer,
            ">mintx_highk_{} k={} len={} kmers={} mean_cov={:.3}",
            index + 1,
            k,
            unitig.sequence.len(),
            unitig.kmers,
            unitig.mean_coverage
        )?;
        for chunk in unitig.sequence.chunks(80) {
            writer.write_all(chunk)?;
            writer.write_all(b"\n")?;
        }
    }
    writer.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn solid_from_sequences(sequences: &[&[u8]], k: usize, min_count: u32) -> WideSolidKmers {
        let mut observed = Vec::new();
        for sequence in sequences {
            scan_kmers(sequence, k, |kmer| observed.push(kmer));
        }
        observed.sort_unstable();
        let mut entries = Vec::new();
        let mut index = 0;
        while index < observed.len() {
            let kmer = observed[index];
            let mut end = index + 1;
            while end < observed.len() && observed[end] == kmer {
                end += 1;
            }
            let count = (end - index) as u32;
            if count >= min_count {
                entries.push((kmer, count));
            }
            index = end;
        }
        WideSolidKmers { entries }
    }

    #[test]
    fn wide_kmer_roundtrip_supports_k49() {
        let sequence = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA";
        let mut observed = Vec::new();
        scan_kmers(sequence, 49, |kmer| observed.push(kmer));
        assert_eq!(observed.len(), sequence.len() - 49 + 1);
        assert_eq!(decode_kmer(observed[0], 49), sequence[..49]);
    }

    #[test]
    fn builds_one_linear_high_k_unitig() {
        let sequence = b"AAACCGGTTACGATC";
        let solid = solid_from_sequences(&[sequence, sequence], 5, 2);
        let unitigs = build_unitigs(&solid, 5, 5);
        assert!(unitigs.iter().any(|unitig| unitig.sequence == sequence));
    }

    #[test]
    fn invalid_base_breaks_wide_kmer_scan() {
        let mut observed = Vec::new();
        scan_kmers(b"AAAAANCCCCC", 5, |kmer| {
            observed.push(decode_kmer(kmer, 5))
        });
        assert_eq!(observed, [b"AAAAA".to_vec(), b"CCCCC".to_vec()]);
    }

    #[test]
    fn read_threads_materialize_branched_transcripts() {
        let first = b"AAAACCCCGGGGTTTT";
        let second = b"AAAACCCCAAAATTTT";
        let k = 5;
        let solid = solid_from_sequences(&[first, first, second, second], k, 2);
        let unitigs = build_unitigs(&solid, k, k);
        let index = build_unique_unitig_index(&unitigs, k);
        let mut transitions = HashMap::new();
        for sequence in [first.as_slice(), first, second, second] {
            observe_sequence_transitions(sequence, k, &unitigs, &index, &mut transitions);
        }
        let paths = materialize_supported_paths(&unitigs, &transitions, k, k, 2, 0.0, 16, 100);
        assert!(paths
            .iter()
            .any(|sequence| sequence.windows(first.len()).any(|window| window == first)));
        assert!(paths.iter().any(|sequence| {
            sequence
                .windows(second.len())
                .any(|window| window == second)
        }));
    }

    #[test]
    fn paired_link_projects_through_unique_graph_path() {
        let unitigs = [b"AAACCC".as_slice(), b"CCCGGG", b"GGGTTT"]
            .into_iter()
            .map(|sequence| HighKUnitig {
                sequence: sequence.to_vec(),
                kmers: 4,
                mean_coverage: 2.0,
            })
            .collect::<Vec<_>>();
        let topology = build_unitig_topology(&unitigs, 3);
        let pair_links = HashMap::from([((0, 2), 2)]);
        let projected = project_pair_links_to_edges(&unitigs, &topology, &pair_links, 3, 1, 4, 32);
        assert_eq!(projected.get(&(0, 1)), Some(&2));
        assert_eq!(projected.get(&(1, 2)), Some(&2));
    }
}
