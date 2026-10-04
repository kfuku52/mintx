use std::collections::{HashMap, HashSet};
use std::fs::{create_dir_all, remove_file, rename, File, OpenOptions};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Component, Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::Parser;
use mintx_io::{normalized_pair_id, Reader, Record};
use mintx_kmer::{encode_base, for_each_canonical_kmer, validate_k};

const SCHEMA_VERSION: usize = 1;
const RAW_COUNT_THRESHOLD: u64 = 1;
const IDENTIFIABILITY_SCOPE: &str = "not_measured";
const CANONICAL_CODEC: &str = "two_bit_u128_acgt_min_forward_reverse_complement";

#[derive(Debug, Parser)]
#[command(about = "Truth-targeted exact read k-mer audit for MinTx-v2 failure attribution")]
struct Args {
    /// Truth/reference transcript FASTA; .gz is supported.
    #[arg(long)]
    truth: PathBuf,

    /// Attribution TSV whose first column contains target transcript names.
    #[arg(long)]
    attribution_tsv: PathBuf,

    /// Left or unpaired read FASTA/FASTQ; .gz is supported.
    #[arg(long)]
    left: PathBuf,

    /// Optional right read FASTA/FASTQ; mates are scanned independently.
    #[arg(long)]
    right: Option<PathBuf>,

    /// Target k-mer length. k+1 must also fit the canonical codec.
    #[arg(short = 'k', default_value_t = 27)]
    k: usize,

    /// Exact occurrence count required for a target key to be called solid.
    #[arg(long, default_value_t = 3)]
    solid_count: u64,

    /// Longest contiguous target fraction required for stage readiness.
    #[arg(long, default_value_t = 0.90)]
    full_threshold: f64,

    /// Per-target audit TSV.
    #[arg(long)]
    out: PathBuf,

    /// Two-column summary and metadata TSV.
    #[arg(long)]
    summary_out: PathBuf,

    /// Optional per-position raw k/k+1 counts. Zero-based target coordinates;
    /// sequence_scope is read from that named attribution TSV column, if present.
    #[arg(long)]
    positions_out: Option<PathBuf>,

    /// Add distinct input-pair counts to positions. Requires --right and
    /// --positions-out; matched normalized IDs are checked. This does not
    /// establish PCR independence, read placement, or fragment phasing.
    #[arg(long)]
    distinct_pair_counts: bool,
}

#[derive(Debug)]
struct AttributionTargets {
    names: Vec<String>,
    rows: u64,
    duplicate_rows: u64,
    header_present: bool,
    sequence_scopes: HashMap<String, String>,
}

#[derive(Debug, Default, Clone, Copy)]
struct TruthScanStats {
    records: u64,
    bases: u64,
}

#[derive(Debug)]
struct TargetSequence {
    name: String,
    sequence: Vec<u8>,
}

#[derive(Debug, Default)]
struct KeyIndex {
    lookup: HashMap<u128, usize>,
    counts: Vec<u64>,
}

impl KeyIndex {
    fn intern(&mut self, bits: u128) -> usize {
        if let Some(&index) = self.lookup.get(&bits) {
            return index;
        }
        let index = self.counts.len();
        self.lookup.insert(bits, index);
        self.counts.push(0);
        index
    }

    fn observe_sequence(&mut self, sequence: &[u8], k: usize) -> (u64, u64) {
        self.observe_sequence_with_hits(sequence, k, None)
    }

    fn observe_sequence_with_hits(
        &mut self,
        sequence: &[u8],
        k: usize,
        mut hits: Option<&mut Vec<usize>>,
    ) -> (u64, u64) {
        let lookup = &self.lookup;
        let counts = &mut self.counts;
        let mut valid_windows = 0_u64;
        let mut targeted_observations = 0_u64;
        for_each_canonical_kmer(sequence, k, |_, canonical| {
            valid_windows += 1;
            if let Some(&index) = lookup.get(&canonical.bits) {
                counts[index] = counts[index].saturating_add(1);
                targeted_observations += 1;
                if let Some(hits) = hits.as_deref_mut() {
                    hits.push(index);
                }
            }
        });
        (valid_windows, targeted_observations)
    }

    fn count(&self, index: usize) -> u64 {
        self.counts[index]
    }
}

#[derive(Debug)]
struct DistinctPairCounts {
    kmer_counts: Vec<u64>,
    transition_counts: Vec<u64>,
    input_pairs: u64,
}

fn add_distinct_pair_hits(hits: &mut Vec<usize>, counts: &mut [u64]) {
    hits.sort_unstable();
    hits.dedup();
    for &key in hits.iter() {
        counts[key] = counts[key].saturating_add(1);
    }
}

#[derive(Debug)]
struct TargetProfile {
    name: String,
    length: usize,
    contains_ambiguous_bases: bool,
    ambiguous_base_positions: Vec<usize>,
    kmer_windows: Vec<Option<usize>>,
    transition_windows: Vec<Option<usize>>,
}

#[derive(Debug, Default, Clone, Copy)]
struct ReadScanStats {
    records: u64,
    bases: u64,
    fastq_records: u64,
    ambiguous_bases: u64,
    possible_kmer_windows: u64,
    valid_kmer_windows: u64,
    targeted_kmer_observations: u64,
    possible_transition_windows: u64,
    valid_transition_windows: u64,
    targeted_transition_observations: u64,
}

impl ReadScanStats {
    fn merge(&mut self, other: Self) {
        self.records = self.records.saturating_add(other.records);
        self.bases = self.bases.saturating_add(other.bases);
        self.fastq_records = self.fastq_records.saturating_add(other.fastq_records);
        self.ambiguous_bases = self.ambiguous_bases.saturating_add(other.ambiguous_bases);
        self.possible_kmer_windows = self
            .possible_kmer_windows
            .saturating_add(other.possible_kmer_windows);
        self.valid_kmer_windows = self
            .valid_kmer_windows
            .saturating_add(other.valid_kmer_windows);
        self.targeted_kmer_observations = self
            .targeted_kmer_observations
            .saturating_add(other.targeted_kmer_observations);
        self.possible_transition_windows = self
            .possible_transition_windows
            .saturating_add(other.possible_transition_windows);
        self.valid_transition_windows = self
            .valid_transition_windows
            .saturating_add(other.valid_transition_windows);
        self.targeted_transition_observations = self
            .targeted_transition_observations
            .saturating_add(other.targeted_transition_observations);
    }
}

#[derive(Debug, Clone, Eq, PartialEq)]
struct TargetMetrics {
    transcript: String,
    length: usize,
    valid_kmer_windows: usize,
    invalid_kmer_windows: usize,
    unique_kmer_keys: usize,
    repeated_kmer_windows: usize,
    raw_observed_kmer_windows: usize,
    solid_kmer_windows: usize,
    valid_transition_windows: usize,
    invalid_transition_windows: usize,
    unique_transition_keys: usize,
    repeated_transition_windows: usize,
    raw_observed_transition_windows: usize,
    solid_transition_windows: usize,
    longest_raw_run_bases: usize,
    longest_solid_run_bases: usize,
    raw_path_meets_full_threshold: bool,
    solid_path_meets_full_threshold: bool,
    classification: &'static str,
}

fn main() -> Result<()> {
    run(Args::parse())
}

fn run(args: Args) -> Result<()> {
    validate_args(&args)?;
    let attribution =
        read_attribution_targets(&args.attribution_tsv, args.positions_out.is_some())?;
    let (targets, truth_stats) = load_target_sequences(&args.truth, &attribution.names)?;
    let (profiles, mut kmer_index, mut transition_index) = build_target_profiles(targets, args.k);

    let (left_stats, right_stats, pair_counts) = if args.distinct_pair_counts {
        let (left, right, pairs) = scan_read_pairs(
            &args.left,
            args.right.as_deref().expect("right input was validated"),
            args.k,
            &mut kmer_index,
            &mut transition_index,
        )?;
        (left, right, Some(pairs))
    } else {
        let left = scan_reads(&args.left, args.k, &mut kmer_index, &mut transition_index)?;
        let right = args
            .right
            .as_deref()
            .map(|path| scan_reads(path, args.k, &mut kmer_index, &mut transition_index))
            .transpose()?
            .unwrap_or_default();
        (left, right, None)
    };
    let mut all_read_stats = left_stats;
    all_read_stats.merge(right_stats);

    let metrics = profiles
        .iter()
        .map(|profile| {
            measure_target(
                profile,
                &kmer_index,
                &transition_index,
                args.k,
                args.solid_count,
                args.full_threshold,
            )
        })
        .collect::<Vec<_>>();
    write_detail(&args.out, &metrics)?;
    write_summary(
        &args,
        &attribution,
        truth_stats,
        left_stats,
        right_stats,
        all_read_stats,
        kmer_index.lookup.len(),
        transition_index.lookup.len(),
        &metrics,
        pair_counts.as_ref(),
    )?;
    if let Some(path) = &args.positions_out {
        write_positions(
            path,
            &profiles,
            &kmer_index,
            &transition_index,
            &attribution.sequence_scopes,
            args.k,
            args.solid_count,
            pair_counts.as_ref(),
        )?;
    }
    Ok(())
}

fn validate_args(args: &Args) -> Result<()> {
    if args.distinct_pair_counts && (args.right.is_none() || args.positions_out.is_none()) {
        bail!("--distinct-pair-counts requires --right and --positions-out");
    }
    validate_k(args.k).context("invalid targeted audit k")?;
    let transition_k = args
        .k
        .checked_add(1)
        .context("targeted audit k+1 overflowed")?;
    validate_k(transition_k).context("targeted audit requires k+1 to fit the canonical codec")?;
    if args.solid_count == 0 {
        bail!("--solid-count must be positive");
    }
    if !args.full_threshold.is_finite() || args.full_threshold <= 0.0 || args.full_threshold > 1.0 {
        bail!("--full-threshold must be finite and in (0, 1]");
    }
    let inputs = [
        ("truth input", Some(&args.truth)),
        ("attribution input", Some(&args.attribution_tsv)),
        ("left-read input", Some(&args.left)),
        ("right-read input", args.right.as_ref()),
    ];
    let outputs = [
        ("detail output", Some(&args.out)),
        ("summary output", Some(&args.summary_out)),
        ("position output", args.positions_out.as_ref()),
    ];
    for (output_index, (output_label, output)) in outputs.iter().enumerate() {
        let Some(output) = output else {
            continue;
        };
        for (input_label, input) in inputs {
            let Some(input) = input else {
                continue;
            };
            if paths_alias(output, input)? {
                bail!(
                    "{output_label} {} aliases {input_label} {}",
                    output.display(),
                    input.display()
                );
            }
        }
        for (other_label, other) in outputs.iter().skip(output_index + 1) {
            let Some(other) = other else {
                continue;
            };
            if paths_alias(output, other)? {
                bail!(
                    "{output_label} {} aliases {other_label} {}",
                    output.display(),
                    other.display()
                );
            }
        }
    }
    Ok(())
}

fn paths_alias(left: &Path, right: &Path) -> Result<bool> {
    Ok(normalize_alias_path(left)? == normalize_alias_path(right)?
        || paths_refer_to_same_existing_file(left, right))
}

fn normalize_alias_path(path: &Path) -> Result<PathBuf> {
    let absolute = if path.is_absolute() {
        path.to_path_buf()
    } else {
        std::env::current_dir()
            .context("failed to resolve current directory for output alias validation")?
            .join(path)
    };
    let mut existing = absolute;
    let mut suffix = Vec::new();
    loop {
        match std::fs::canonicalize(&existing) {
            Ok(mut resolved) => {
                for component in suffix.iter().rev() {
                    resolved.push(component);
                }
                return Ok(lexically_normalize_path(&resolved));
            }
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                let Some(name) = existing.file_name() else {
                    return Err(error).with_context(|| {
                        format!("failed to normalize output path {}", path.display())
                    });
                };
                suffix.push(name.to_os_string());
                if !existing.pop() {
                    return Err(error).with_context(|| {
                        format!("failed to normalize output path {}", path.display())
                    });
                }
            }
            Err(error) => {
                return Err(error).with_context(|| {
                    format!("failed to normalize output path {}", path.display())
                });
            }
        }
    }
}

fn lexically_normalize_path(path: &Path) -> PathBuf {
    let mut normalized = PathBuf::new();
    for component in path.components() {
        match component {
            Component::Prefix(prefix) => normalized.push(prefix.as_os_str()),
            Component::RootDir => normalized.push(component.as_os_str()),
            Component::CurDir => {}
            Component::ParentDir => {
                normalized.pop();
            }
            Component::Normal(value) => normalized.push(value),
        }
    }
    normalized
}

#[cfg(unix)]
fn paths_refer_to_same_existing_file(left: &Path, right: &Path) -> bool {
    use std::os::unix::fs::MetadataExt;

    let (Ok(left), Ok(right)) = (std::fs::metadata(left), std::fs::metadata(right)) else {
        return false;
    };
    left.dev() == right.dev() && left.ino() == right.ino()
}

#[cfg(not(unix))]
fn paths_refer_to_same_existing_file(_left: &Path, _right: &Path) -> bool {
    false
}

fn read_attribution_targets(path: &Path, include_scopes: bool) -> Result<AttributionTargets> {
    let file = File::open(path)
        .with_context(|| format!("failed to open attribution TSV {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut names = Vec::new();
    let mut seen = HashSet::new();
    let mut rows = 0_u64;
    let mut duplicate_rows = 0_u64;
    let mut first_nonempty = true;
    let mut header_present = false;
    let mut scope_column = None;
    let mut sequence_scopes = HashMap::new();
    for (line_index, line) in reader.lines().enumerate() {
        let line = line.with_context(|| {
            format!(
                "failed to read attribution TSV {} line {}",
                path.display(),
                line_index + 1
            )
        })?;
        if line.trim().is_empty() {
            continue;
        }
        let first = line
            .split('\t')
            .next()
            .unwrap_or_default()
            .trim()
            .trim_start_matches('\u{feff}');
        if first_nonempty {
            first_nonempty = false;
            if matches!(
                first.to_ascii_lowercase().as_str(),
                "transcript" | "target" | "name"
            ) {
                header_present = true;
                if include_scopes {
                    scope_column = line
                        .split('\t')
                        .position(|column| column.trim() == "sequence_scope");
                }
                continue;
            }
        }
        if let Some(column) = scope_column {
            let scope = line.split('\t').nth(column).unwrap_or_default().trim();
            if !scope.is_empty() {
                if let Some(previous) = sequence_scopes.insert(first.to_string(), scope.to_string())
                {
                    if previous != scope {
                        bail!(
                            "conflicting sequence_scope for target {first} in {}",
                            path.display()
                        );
                    }
                }
            }
        }
        if first.is_empty() {
            bail!(
                "empty first-column transcript name in {} line {}",
                path.display(),
                line_index + 1
            );
        }
        rows += 1;
        if seen.insert(first.to_string()) {
            names.push(first.to_string());
        } else {
            duplicate_rows += 1;
        }
    }
    if names.is_empty() {
        bail!(
            "attribution TSV {} contains no target transcript names",
            path.display()
        );
    }
    Ok(AttributionTargets {
        names,
        rows,
        duplicate_rows,
        header_present,
        sequence_scopes,
    })
}

fn load_target_sequences(
    truth_path: &Path,
    target_names: &[String],
) -> Result<(Vec<TargetSequence>, TruthScanStats)> {
    let wanted = target_names.iter().cloned().collect::<HashSet<_>>();
    let mut loaded = HashMap::<String, Vec<u8>>::new();
    let mut stats = TruthScanStats::default();
    let mut reader = Reader::from_path(truth_path)?;
    while let Some(record) = reader.next_record()? {
        if record.qual.is_some() {
            bail!("--truth must be FASTA, but record {} is FASTQ", record.id);
        }
        stats.records += 1;
        stats.bases = stats.bases.saturating_add(record.seq.len() as u64);
        if wanted.contains(&record.id) && loaded.insert(record.id.clone(), record.seq).is_some() {
            bail!(
                "truth FASTA {} contains duplicate target transcript {}",
                truth_path.display(),
                record.id
            );
        }
    }
    let missing = target_names
        .iter()
        .filter(|name| !loaded.contains_key(*name))
        .take(10)
        .cloned()
        .collect::<Vec<_>>();
    if !missing.is_empty() {
        let total_missing = target_names
            .iter()
            .filter(|name| !loaded.contains_key(*name))
            .count();
        bail!(
            "truth FASTA {} is missing {total_missing} attribution targets; first missing: {}",
            truth_path.display(),
            missing.join(",")
        );
    }
    let targets = target_names
        .iter()
        .map(|name| TargetSequence {
            name: name.clone(),
            sequence: loaded
                .remove(name)
                .expect("target presence was checked before ordered extraction"),
        })
        .collect();
    Ok((targets, stats))
}

fn build_target_profiles(
    targets: Vec<TargetSequence>,
    k: usize,
) -> (Vec<TargetProfile>, KeyIndex, KeyIndex) {
    let mut kmer_index = KeyIndex::default();
    let mut transition_index = KeyIndex::default();
    let profiles = targets
        .into_iter()
        .map(|target| {
            let kmer_windows = index_target_windows(&target.sequence, k, &mut kmer_index);
            let transition_windows =
                index_target_windows(&target.sequence, k + 1, &mut transition_index);
            TargetProfile {
                name: target.name,
                length: target.sequence.len(),
                contains_ambiguous_bases: target
                    .sequence
                    .iter()
                    .any(|&base| encode_base(base).is_none()),
                ambiguous_base_positions: target
                    .sequence
                    .iter()
                    .enumerate()
                    .filter_map(|(position, &base)| encode_base(base).is_none().then_some(position))
                    .collect(),
                kmer_windows,
                transition_windows,
            }
        })
        .collect();
    (profiles, kmer_index, transition_index)
}

fn index_target_windows(sequence: &[u8], k: usize, index: &mut KeyIndex) -> Vec<Option<usize>> {
    let mut windows = vec![None; possible_windows(sequence.len(), k)];
    for_each_canonical_kmer(sequence, k, |offset, canonical| {
        windows[offset] = Some(index.intern(canonical.bits));
    });
    windows
}

fn scan_reads(
    path: &Path,
    k: usize,
    kmer_index: &mut KeyIndex,
    transition_index: &mut KeyIndex,
) -> Result<ReadScanStats> {
    let mut reader = Reader::from_path(path)?;
    let mut stats = ReadScanStats::default();
    while let Some(record) = reader.next_record()? {
        stats.records += 1;
        stats.bases = stats.bases.saturating_add(record.seq.len() as u64);
        stats.fastq_records += u64::from(record.qual.is_some());
        stats.ambiguous_bases = stats.ambiguous_bases.saturating_add(
            record
                .seq
                .iter()
                .filter(|&&base| encode_base(base).is_none())
                .count() as u64,
        );
        stats.possible_kmer_windows = stats
            .possible_kmer_windows
            .saturating_add(possible_windows(record.seq.len(), k) as u64);
        stats.possible_transition_windows = stats
            .possible_transition_windows
            .saturating_add(possible_windows(record.seq.len(), k + 1) as u64);
        let (valid_kmers, targeted_kmers) = kmer_index.observe_sequence(&record.seq, k);
        let (valid_transitions, targeted_transitions) =
            transition_index.observe_sequence(&record.seq, k + 1);
        stats.valid_kmer_windows = stats.valid_kmer_windows.saturating_add(valid_kmers);
        stats.targeted_kmer_observations = stats
            .targeted_kmer_observations
            .saturating_add(targeted_kmers);
        stats.valid_transition_windows = stats
            .valid_transition_windows
            .saturating_add(valid_transitions);
        stats.targeted_transition_observations = stats
            .targeted_transition_observations
            .saturating_add(targeted_transitions);
    }
    Ok(stats)
}

fn scan_read_pairs(
    left: &Path,
    right: &Path,
    k: usize,
    kmer_index: &mut KeyIndex,
    transition_index: &mut KeyIndex,
) -> Result<(ReadScanStats, ReadScanStats, DistinctPairCounts)> {
    let mut left_reader = Reader::from_path(left)?;
    let mut right_reader = Reader::from_path(right)?;
    let mut left_stats = ReadScanStats::default();
    let mut right_stats = ReadScanStats::default();
    let mut pairs = DistinctPairCounts {
        kmer_counts: vec![0; kmer_index.counts.len()],
        transition_counts: vec![0; transition_index.counts.len()],
        input_pairs: 0,
    };
    // Reuse only the current pair's targeted hit buffers. Occurrences within
    // either mate and across both mates contribute once to this pair's count.
    let mut kmer_hits = Vec::new();
    let mut transition_hits = Vec::new();
    loop {
        let records = (left_reader.next_record()?, right_reader.next_record()?);
        let (left_record, right_record) = match records {
            (None, None) => break,
            (Some(left_record), Some(right_record)) => (left_record, right_record),
            _ => bail!(
                "paired read files have different record counts after {} matched input pairs",
                pairs.input_pairs
            ),
        };
        let left_id = normalized_pair_id(&left_record.id);
        let right_id = normalized_pair_id(&right_record.id);
        if left_id.is_empty() || left_id != right_id {
            bail!(
                "normalized mate IDs differ at input pair {}: {} versus {}",
                pairs.input_pairs,
                left_record.id,
                right_record.id
            );
        }
        kmer_hits.clear();
        transition_hits.clear();
        observe_paired_record(
            &left_record,
            k,
            kmer_index,
            transition_index,
            &mut kmer_hits,
            &mut transition_hits,
            &mut left_stats,
        );
        observe_paired_record(
            &right_record,
            k,
            kmer_index,
            transition_index,
            &mut kmer_hits,
            &mut transition_hits,
            &mut right_stats,
        );
        add_distinct_pair_hits(&mut kmer_hits, &mut pairs.kmer_counts);
        add_distinct_pair_hits(&mut transition_hits, &mut pairs.transition_counts);
        pairs.input_pairs = pairs.input_pairs.saturating_add(1);
    }
    Ok((left_stats, right_stats, pairs))
}

#[allow(clippy::too_many_arguments)]
fn observe_paired_record(
    record: &Record,
    k: usize,
    kmer_index: &mut KeyIndex,
    transition_index: &mut KeyIndex,
    kmer_hits: &mut Vec<usize>,
    transition_hits: &mut Vec<usize>,
    stats: &mut ReadScanStats,
) {
    stats.records += 1;
    stats.bases = stats.bases.saturating_add(record.seq.len() as u64);
    stats.fastq_records += u64::from(record.qual.is_some());
    stats.ambiguous_bases = stats.ambiguous_bases.saturating_add(
        record
            .seq
            .iter()
            .filter(|&&base| encode_base(base).is_none())
            .count() as u64,
    );
    stats.possible_kmer_windows = stats
        .possible_kmer_windows
        .saturating_add(possible_windows(record.seq.len(), k) as u64);
    stats.possible_transition_windows = stats
        .possible_transition_windows
        .saturating_add(possible_windows(record.seq.len(), k + 1) as u64);
    let (valid_kmers, targeted_kmers) =
        kmer_index.observe_sequence_with_hits(&record.seq, k, Some(kmer_hits));
    let (valid_transitions, targeted_transitions) =
        transition_index.observe_sequence_with_hits(&record.seq, k + 1, Some(transition_hits));
    stats.valid_kmer_windows = stats.valid_kmer_windows.saturating_add(valid_kmers);
    stats.targeted_kmer_observations = stats
        .targeted_kmer_observations
        .saturating_add(targeted_kmers);
    stats.valid_transition_windows = stats
        .valid_transition_windows
        .saturating_add(valid_transitions);
    stats.targeted_transition_observations = stats
        .targeted_transition_observations
        .saturating_add(targeted_transitions);
}

fn measure_target(
    profile: &TargetProfile,
    kmer_index: &KeyIndex,
    transition_index: &KeyIndex,
    k: usize,
    solid_count: u64,
    full_threshold: f64,
) -> TargetMetrics {
    let valid_kmer_windows = valid_window_count(&profile.kmer_windows);
    let valid_transition_windows = valid_window_count(&profile.transition_windows);
    let unique_kmer_keys = unique_window_key_count(&profile.kmer_windows);
    let unique_transition_keys = unique_window_key_count(&profile.transition_windows);
    let raw_observed_kmer_windows =
        supported_window_count(&profile.kmer_windows, kmer_index, RAW_COUNT_THRESHOLD);
    let solid_kmer_windows = supported_window_count(&profile.kmer_windows, kmer_index, solid_count);
    let raw_observed_transition_windows = supported_window_count(
        &profile.transition_windows,
        transition_index,
        RAW_COUNT_THRESHOLD,
    );
    let solid_transition_windows =
        supported_window_count(&profile.transition_windows, transition_index, solid_count);
    let longest_raw_run_bases = longest_supported_run_bases(
        &profile.kmer_windows,
        &profile.transition_windows,
        kmer_index,
        transition_index,
        RAW_COUNT_THRESHOLD,
        k,
    );
    let longest_solid_run_bases = longest_supported_run_bases(
        &profile.kmer_windows,
        &profile.transition_windows,
        kmer_index,
        transition_index,
        solid_count,
        k,
    );
    let raw_path_meets_full_threshold =
        fraction_meets(longest_raw_run_bases, profile.length, full_threshold);
    let solid_path_meets_full_threshold =
        fraction_meets(longest_solid_run_bases, profile.length, full_threshold);
    let classification = if profile.length < k {
        "target_shorter_than_k"
    } else if profile.contains_ambiguous_bases {
        "target_contains_ambiguous_bases"
    } else if !raw_path_meets_full_threshold {
        "raw_read_absent"
    } else if !solid_path_meets_full_threshold {
        "subthreshold"
    } else {
        "graph_key_ready"
    };
    TargetMetrics {
        transcript: profile.name.clone(),
        length: profile.length,
        valid_kmer_windows,
        invalid_kmer_windows: profile.kmer_windows.len() - valid_kmer_windows,
        unique_kmer_keys,
        repeated_kmer_windows: valid_kmer_windows.saturating_sub(unique_kmer_keys),
        raw_observed_kmer_windows,
        solid_kmer_windows,
        valid_transition_windows,
        invalid_transition_windows: profile.transition_windows.len() - valid_transition_windows,
        unique_transition_keys,
        repeated_transition_windows: valid_transition_windows
            .saturating_sub(unique_transition_keys),
        raw_observed_transition_windows,
        solid_transition_windows,
        longest_raw_run_bases,
        longest_solid_run_bases,
        raw_path_meets_full_threshold,
        solid_path_meets_full_threshold,
        classification,
    }
}

fn valid_window_count(windows: &[Option<usize>]) -> usize {
    windows.iter().filter(|window| window.is_some()).count()
}

fn unique_window_key_count(windows: &[Option<usize>]) -> usize {
    windows
        .iter()
        .filter_map(|window| *window)
        .collect::<HashSet<_>>()
        .len()
}

fn supported_window_count(windows: &[Option<usize>], index: &KeyIndex, threshold: u64) -> usize {
    windows
        .iter()
        .filter(|window| window.is_some_and(|key_index| index.count(key_index) >= threshold))
        .count()
}

fn longest_supported_run_bases(
    kmer_windows: &[Option<usize>],
    transition_windows: &[Option<usize>],
    kmer_index: &KeyIndex,
    transition_index: &KeyIndex,
    threshold: u64,
    k: usize,
) -> usize {
    let mut current = 0_usize;
    let mut longest = 0_usize;
    for (offset, window) in kmer_windows.iter().enumerate() {
        let kmer_supported =
            window.is_some_and(|key_index| kmer_index.count(key_index) >= threshold);
        if !kmer_supported {
            current = 0;
            continue;
        }
        let extends_previous = offset > 0
            && current > 0
            && transition_windows
                .get(offset - 1)
                .copied()
                .flatten()
                .is_some_and(|key_index| transition_index.count(key_index) >= threshold);
        current = if extends_previous { current + 1 } else { k };
        longest = longest.max(current);
    }
    longest
}

fn possible_windows(sequence_length: usize, k: usize) -> usize {
    if sequence_length < k {
        0
    } else {
        sequence_length - k + 1
    }
}

fn fraction_meets(numerator: usize, denominator: usize, threshold: f64) -> bool {
    denominator > 0 && numerator as f64 / denominator as f64 >= threshold
}

fn write_detail(path: &Path, metrics: &[TargetMetrics]) -> Result<()> {
    write_atomically(path, "targeted k-mer detail TSV", |writer| {
        writeln!(
            writer,
            "transcript\tlength\tvalid_kmer_windows\tinvalid_kmer_windows\tunique_kmer_keys\trepeated_kmer_windows\traw_observed_kmer_windows\traw_observed_kmer_fraction\tsolid_kmer_windows\tsolid_kmer_fraction\tvalid_transition_windows\tinvalid_transition_windows\tunique_transition_keys\trepeated_transition_windows\traw_observed_transition_windows\traw_observed_transition_fraction\tsolid_transition_windows\tsolid_transition_fraction\tlongest_raw_run_bases\tlongest_raw_run_fraction\tlongest_solid_run_bases\tlongest_solid_run_fraction\traw_path_meets_full_threshold\tsolid_path_meets_full_threshold\tclassification\tidentifiability"
        )?;
        for metric in metrics {
            writeln!(
                writer,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                metric.transcript,
                metric.length,
                metric.valid_kmer_windows,
                metric.invalid_kmer_windows,
                metric.unique_kmer_keys,
                metric.repeated_kmer_windows,
                metric.raw_observed_kmer_windows,
                format_fraction(metric.raw_observed_kmer_windows, metric.valid_kmer_windows),
                metric.solid_kmer_windows,
                format_fraction(metric.solid_kmer_windows, metric.valid_kmer_windows),
                metric.valid_transition_windows,
                metric.invalid_transition_windows,
                metric.unique_transition_keys,
                metric.repeated_transition_windows,
                metric.raw_observed_transition_windows,
                format_fraction(
                    metric.raw_observed_transition_windows,
                    metric.valid_transition_windows
                ),
                metric.solid_transition_windows,
                format_fraction(
                    metric.solid_transition_windows,
                    metric.valid_transition_windows
                ),
                metric.longest_raw_run_bases,
                format_fraction(metric.longest_raw_run_bases, metric.length),
                metric.longest_solid_run_bases,
                format_fraction(metric.longest_solid_run_bases, metric.length),
                u8::from(metric.raw_path_meets_full_threshold),
                u8::from(metric.solid_path_meets_full_threshold),
                metric.classification,
                IDENTIFIABILITY_SCOPE,
            )?;
        }
        Ok(())
    })
}

#[allow(clippy::too_many_arguments)]
fn write_positions(
    path: &Path,
    profiles: &[TargetProfile],
    kmer_index: &KeyIndex,
    transition_index: &KeyIndex,
    sequence_scopes: &HashMap<String, String>,
    k: usize,
    solid_count: u64,
    pair_counts: Option<&DistinctPairCounts>,
) -> Result<()> {
    write_atomically(path, "targeted raw position-count TSV", |writer| {
        write!(writer, "profile_schema_version\ttranscript\tsequence_scope\tread_surface\ttarget_length\tk\tsolid_count\tposition0\tbase_valid\tkmer_state\tkmer_occurrence_count\ttransition_state\ttransition_occurrence_count")?;
        if pair_counts.is_some() {
            write!(
                writer,
                "\tkmer_distinct_input_pairs\ttransition_distinct_input_pairs"
            )?;
        }
        writeln!(writer, "\tidentifiability")?;
        let profile_schema = if pair_counts.is_some() { 2 } else { 1 };
        for profile in profiles {
            let scope = sequence_scopes
                .get(&profile.name)
                .map(String::as_str)
                .unwrap_or("provided_target_sequence");
            let scope = sanitize_tsv_value(scope);
            for position in 0..profile.length {
                write!(
                    writer,
                    "{profile_schema}\t{}\t{}\traw_uncorrected\t{}\t{}\t{}\t{}\t{}",
                    profile.name,
                    scope,
                    profile.length,
                    k,
                    solid_count,
                    position,
                    u8::from(
                        profile
                            .ambiguous_base_positions
                            .binary_search(&position)
                            .is_err()
                    ),
                )?;
                write_position_window(writer, profile.kmer_windows.get(position), kmer_index)?;
                write_position_window(
                    writer,
                    profile.transition_windows.get(position),
                    transition_index,
                )?;
                if let Some(pairs) = pair_counts {
                    write_position_pair_count(
                        writer,
                        profile.kmer_windows.get(position),
                        &pairs.kmer_counts,
                    )?;
                    write_position_pair_count(
                        writer,
                        profile.transition_windows.get(position),
                        &pairs.transition_counts,
                    )?;
                }
                writeln!(writer, "\t{IDENTIFIABILITY_SCOPE}")?;
            }
        }
        Ok(())
    })
}

fn write_position_pair_count(
    writer: &mut impl Write,
    window: Option<&Option<usize>>,
    counts: &[u64],
) -> Result<()> {
    if let Some(Some(key)) = window {
        write!(writer, "\t{}", counts[*key])?;
    } else {
        write!(writer, "\tNA")?;
    }
    Ok(())
}

fn write_position_window(
    writer: &mut impl Write,
    window: Option<&Option<usize>>,
    index: &KeyIndex,
) -> Result<()> {
    match window {
        None => write!(writer, "\toutside_target\tNA")?,
        Some(None) => write!(writer, "\tinvalid_bases\tNA")?,
        Some(Some(key)) => write!(writer, "\tvalid\t{}", index.count(*key))?,
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn write_summary(
    path_args: &Args,
    attribution: &AttributionTargets,
    truth_stats: TruthScanStats,
    left_stats: ReadScanStats,
    right_stats: ReadScanStats,
    all_read_stats: ReadScanStats,
    indexed_unique_kmer_keys: usize,
    indexed_unique_transition_keys: usize,
    metrics: &[TargetMetrics],
    pair_counts: Option<&DistinctPairCounts>,
) -> Result<()> {
    let path = &path_args.summary_out;
    write_atomically(path, "targeted k-mer summary TSV", |writer| {
        writeln!(writer, "metric\tvalue")?;
        write_metric(writer, "audit_schema_version", SCHEMA_VERSION)?;
        write_metric(writer, "audit_name", "targeted_exact_kmer_read_surface")?;
        write_metric(writer, "assembly_semantics_changed", false)?;
        write_metric(writer, "canonical_codec", CANONICAL_CODEC)?;
        write_metric(writer, "k", path_args.k)?;
        write_metric(writer, "transition_k", path_args.k + 1)?;
        write_metric(writer, "raw_observed_count_threshold", RAW_COUNT_THRESHOLD)?;
        write_metric(writer, "solid_count_threshold", path_args.solid_count)?;
        write_metric(
            writer,
            "full_threshold",
            format!("{:.8}", path_args.full_threshold),
        )?;
        write_metric(
            writer,
            "full_threshold_rule",
            "longest_run_fraction_greater_than_or_equal_to_full_threshold",
        )?;
        write_metric(
            writer,
            "count_semantics",
            "exact_key_occurrences_across_left_and_right_records",
        )?;
        write_metric(
            writer,
            "transition_semantics",
            "canonical_exact_k_plus_1_key",
        )?;
        write_metric(
        writer,
        "longest_run_semantics",
        "one supported k-mer spans k bases; each consecutive supported k+1 adjacency extends one base; invalid or unsupported node or adjacency breaks the run",
    )?;
        write_metric(
            writer,
            "pair_semantics",
            "mates_scanned_independently_no_fragment_phasing",
        )?;
        write_metric(writer, "quality_used", false)?;
        write_metric(writer, "correction_used", false)?;
        write_metric(
            writer,
            "fraction_denominator",
            "valid_acgt_target_window_positions",
        )?;
        write_metric(
            writer,
            "ambiguous_base_policy",
            "invalid_windows_excluded_from_fractions_and_break_runs",
        )?;
        write_metric(
            writer,
            "repeat_policy",
            "repeated_target_positions_share_one_canonical_key_count",
        )?;
        write_metric(
            writer,
            "graph_key_ready_semantics",
            "longest_contiguous_solid_k_and_k_plus_1_key_run_fraction_meets_full_threshold",
        )?;
        write_metric(
            writer,
            "raw_read_absent_semantics",
            "longest_contiguous_raw_k_and_k_plus_1_key_run_fraction_is_below_full_threshold",
        )?;
        write_metric(
            writer,
            "classification_fraction_denominator",
            "full_target_length",
        )?;
        write_metric(writer, "identifiability_scope", IDENTIFIABILITY_SCOPE)?;
        write_metric(
        writer,
        "limitations",
        "strict exact-count key model; production quality rescue is not modeled; canonical key coverage does not establish read phasing, graph connectivity, repeat placement, candidate generation, selection, or biological identifiability",
    )?;
        write_metric(
            writer,
            "attribution_header_present",
            attribution.header_present,
        )?;
        write_metric(writer, "attribution_rows", attribution.rows)?;
        write_metric(
            writer,
            "attribution_duplicate_rows",
            attribution.duplicate_rows,
        )?;
        write_metric(writer, "target_transcripts", metrics.len())?;
        write_metric(writer, "truth_records_scanned", truth_stats.records)?;
        write_metric(writer, "truth_bases_scanned", truth_stats.bases)?;
        write_metric(writer, "indexed_unique_kmer_keys", indexed_unique_kmer_keys)?;
        write_metric(
            writer,
            "indexed_unique_transition_keys",
            indexed_unique_transition_keys,
        )?;
        write_metric(writer, "left_records", left_stats.records)?;
        write_metric(writer, "left_bases", left_stats.bases)?;
        write_metric(writer, "right_supplied", path_args.right.is_some())?;
        write_metric(writer, "right_records", right_stats.records)?;
        write_metric(writer, "right_bases", right_stats.bases)?;
        write_metric(writer, "input_records", all_read_stats.records)?;
        write_metric(writer, "input_bases", all_read_stats.bases)?;
        write_metric(writer, "input_fastq_records", all_read_stats.fastq_records)?;
        write_metric(
            writer,
            "input_ambiguous_bases",
            all_read_stats.ambiguous_bases,
        )?;
        write_metric(
            writer,
            "read_possible_kmer_windows",
            all_read_stats.possible_kmer_windows,
        )?;
        write_metric(
            writer,
            "read_valid_kmer_windows",
            all_read_stats.valid_kmer_windows,
        )?;
        write_metric(
            writer,
            "targeted_kmer_observations",
            all_read_stats.targeted_kmer_observations,
        )?;
        write_metric(
            writer,
            "read_possible_transition_windows",
            all_read_stats.possible_transition_windows,
        )?;
        write_metric(
            writer,
            "read_valid_transition_windows",
            all_read_stats.valid_transition_windows,
        )?;
        write_metric(
            writer,
            "targeted_transition_observations",
            all_read_stats.targeted_transition_observations,
        )?;
        for classification in [
            "raw_read_absent",
            "subthreshold",
            "graph_key_ready",
            "target_contains_ambiguous_bases",
            "target_shorter_than_k",
        ] {
            write_metric(
                writer,
                &format!("classification_{classification}"),
                metrics
                    .iter()
                    .filter(|metric| metric.classification == classification)
                    .count(),
            )?;
        }
        if let Some(pairs) = pair_counts {
            write_metric(writer, "distinct_input_pair_counts_used", true)?;
            write_metric(writer, "input_pairs", pairs.input_pairs)?;
            write_metric(
                writer,
                "mate_id_validation",
                "matched_normalized_ids_and_simultaneous_eof",
            )?;
            write_metric(
                writer,
                "distinct_input_pair_count_semantics",
                "each_canonical_target_key_counted_once_per_matched_input_pair_ordinal",
            )?;
            write_metric(
                writer,
                "distinct_input_pair_identity",
                "input_pair_ordinal;named_id_uniqueness_and_PCR_independence_not_measured",
            )?;
            write_metric(writer, "distinct_input_pair_phasing", "not_measured")?;
            write_metric(writer, "position_profile_schema_version", 2)?;
        }
        Ok(())
    })
}

fn write_metric(writer: &mut impl Write, key: &str, value: impl std::fmt::Display) -> Result<()> {
    writeln!(writer, "{key}\t{}", sanitize_tsv_value(&value.to_string()))?;
    Ok(())
}

fn sanitize_tsv_value(value: &str) -> String {
    value.replace(['\t', '\r', '\n'], " ")
}

fn format_fraction(numerator: usize, denominator: usize) -> String {
    if denominator == 0 {
        "NA".to_string()
    } else {
        format!("{:.8}", numerator as f64 / denominator as f64)
    }
}

fn ensure_parent(path: &Path) -> Result<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            create_dir_all(parent)
                .with_context(|| format!("failed to create {}", parent.display()))?;
        }
    }
    Ok(())
}

fn write_atomically(
    path: &Path,
    output_label: &str,
    write: impl FnOnce(&mut BufWriter<File>) -> Result<()>,
) -> Result<()> {
    ensure_parent(path)?;
    let (temporary, file) = create_new_temporary_file(path, output_label)?;
    let mut temporary_guard = TemporaryPathGuard::new(temporary);
    let mut writer = BufWriter::new(file);
    write(&mut writer)?;
    writer.flush()?;
    drop(writer);
    if let Err(error) = rename(temporary_guard.path(), path) {
        return Err(error).with_context(|| {
            format!(
                "failed to atomically replace {} with {}",
                path.display(),
                temporary_guard.path().display()
            )
        });
    }
    temporary_guard.commit();
    Ok(())
}

fn create_new_temporary_file(path: &Path, output_label: &str) -> Result<(PathBuf, File)> {
    for attempt in 0..1024_u32 {
        let mut name = path.as_os_str().to_os_string();
        name.push(format!(
            ".tmp.{}.targeted-kmer-audit.{attempt}",
            std::process::id()
        ));
        let temporary = PathBuf::from(name);
        match OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&temporary)
        {
            Ok(file) => return Ok((temporary, file)),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => {
                return Err(error).with_context(|| {
                    format!(
                        "failed to create {output_label} temporary file {}",
                        temporary.display()
                    )
                });
            }
        }
    }
    bail!(
        "failed to allocate a unique {output_label} temporary file beside {}",
        path.display()
    )
}

struct TemporaryPathGuard {
    path: PathBuf,
    committed: bool,
}

impl TemporaryPathGuard {
    fn new(path: PathBuf) -> Self {
        Self {
            path,
            committed: false,
        }
    }

    fn path(&self) -> &Path {
        &self.path
    }

    fn commit(&mut self) {
        self.committed = true;
    }
}

impl Drop for TemporaryPathGuard {
    fn drop(&mut self) {
        if !self.committed {
            let _ = remove_file(&self.path);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fs;
    use std::sync::atomic::{AtomicU64, Ordering};

    use super::*;

    static NEXT_TEST_ID: AtomicU64 = AtomicU64::new(0);

    struct TestDir(PathBuf);

    impl TestDir {
        fn new() -> Self {
            let id = NEXT_TEST_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                "mintx-v2-targeted-kmer-audit-test-{}-{id}",
                std::process::id()
            ));
            let _ = fs::remove_dir_all(&path);
            fs::create_dir_all(&path).unwrap();
            Self(path)
        }

        fn join(&self, name: &str) -> PathBuf {
            self.0.join(name)
        }
    }

    impl Drop for TestDir {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.0);
        }
    }

    #[test]
    fn repeats_ambiguous_bases_and_threshold_boundaries_are_explicit() {
        let targets = vec![
            TargetSequence {
                name: "repeat".into(),
                sequence: b"AAAAA".to_vec(),
            },
            TargetSequence {
                name: "ambiguous".into(),
                sequence: b"AAANAAA".to_vec(),
            },
        ];
        let (profiles, mut kmers, mut transitions) = build_target_profiles(targets, 3);
        kmers.observe_sequence(b"AAAA", 3);
        transitions.observe_sequence(b"AAAA", 4);

        let repeat_solid_two = measure_target(&profiles[0], &kmers, &transitions, 3, 2, 0.90);
        assert_eq!(repeat_solid_two.valid_kmer_windows, 3);
        assert_eq!(repeat_solid_two.unique_kmer_keys, 1);
        assert_eq!(repeat_solid_two.repeated_kmer_windows, 2);
        assert_eq!(repeat_solid_two.raw_observed_kmer_windows, 3);
        assert_eq!(repeat_solid_two.solid_kmer_windows, 3);
        assert_eq!(repeat_solid_two.raw_observed_transition_windows, 2);
        assert_eq!(repeat_solid_two.solid_transition_windows, 0);
        assert_eq!(repeat_solid_two.longest_raw_run_bases, 5);
        assert_eq!(repeat_solid_two.longest_solid_run_bases, 3);
        assert_eq!(repeat_solid_two.classification, "subthreshold");

        let repeat_solid_one = measure_target(&profiles[0], &kmers, &transitions, 3, 1, 0.90);
        assert_eq!(repeat_solid_one.classification, "graph_key_ready");

        let ambiguous = measure_target(&profiles[1], &kmers, &transitions, 3, 1, 0.90);
        assert_eq!(ambiguous.valid_kmer_windows, 2);
        assert_eq!(ambiguous.invalid_kmer_windows, 3);
        assert_eq!(ambiguous.valid_transition_windows, 0);
        assert_eq!(ambiguous.invalid_transition_windows, 4);
        assert_eq!(ambiguous.longest_raw_run_bases, 3);
        assert_eq!(ambiguous.classification, "target_contains_ambiguous_bases");
    }

    #[test]
    fn longest_run_threshold_is_inclusive_and_missing_transition_splits_the_run() {
        let profile = TargetProfile {
            name: "boundary".into(),
            length: 10,
            contains_ambiguous_bases: false,
            ambiguous_base_positions: Vec::new(),
            kmer_windows: (0..8).map(Some).collect(),
            transition_windows: (0..7).map(Some).collect(),
        };
        let kmer_index = KeyIndex {
            lookup: HashMap::new(),
            counts: vec![1; 8],
        };
        let mut transition_index = KeyIndex {
            lookup: HashMap::new(),
            counts: vec![1; 7],
        };
        transition_index.counts[6] = 0;
        let boundary = measure_target(&profile, &kmer_index, &transition_index, 3, 1, 0.90);
        assert_eq!(boundary.longest_raw_run_bases, 9);
        assert!(boundary.raw_path_meets_full_threshold);
        assert!(boundary.solid_path_meets_full_threshold);
        assert_eq!(boundary.classification, "graph_key_ready");

        let above_boundary =
            measure_target(&profile, &kmer_index, &transition_index, 3, 1, 0.900_001);
        assert!(!above_boundary.raw_path_meets_full_threshold);
        assert_eq!(above_boundary.classification, "raw_read_absent");

        transition_index.counts[3] = 0;
        assert_eq!(
            longest_supported_run_bases(
                &profile.kmer_windows,
                &profile.transition_windows,
                &kmer_index,
                &transition_index,
                1,
                3,
            ),
            6
        );
    }

    #[test]
    fn end_to_end_outputs_joinable_target_rows_and_read_counters() {
        let root = TestDir::new();
        let truth = root.join("truth.fa");
        let attribution = root.join("attribution.tsv");
        let left = root.join("left.fq");
        let right = root.join("right.fa");
        let out = root.join("detail.tsv");
        let summary = root.join("summary.tsv");
        fs::write(
            &truth,
            b">ready\nAAAA\n>subthreshold\nCCCC\n>absent\nACAC\n>ignored\nGGGG\n",
        )
        .unwrap();
        fs::write(
            &attribution,
            b"transcript\tstage_failure\nready\tx\nsubthreshold\tx\nabsent\tx\nready\tx\n",
        )
        .unwrap();
        fs::write(&left, b"@ready-left\nAAAA\n+\nIIII\n@sub\nCCCC\n+\nIIII\n").unwrap();
        fs::write(&right, b">ready-right\nAAAA\n").unwrap();
        fs::write(&out, b"stale detail\n").unwrap();
        fs::write(&summary, b"stale summary\n").unwrap();
        let occupied_detail_temporary = PathBuf::from(format!(
            "{}.tmp.{}.targeted-kmer-audit.0",
            out.display(),
            std::process::id()
        ));
        let occupied_summary_temporary = PathBuf::from(format!(
            "{}.tmp.{}.targeted-kmer-audit.0",
            summary.display(),
            std::process::id()
        ));
        fs::write(&occupied_detail_temporary, b"occupied detail\n").unwrap();
        fs::write(&occupied_summary_temporary, b"occupied summary\n").unwrap();

        run(Args {
            truth,
            attribution_tsv: attribution,
            left,
            right: Some(right),
            k: 3,
            solid_count: 2,
            full_threshold: 0.90,
            out: out.clone(),
            summary_out: summary.clone(),
            positions_out: None,
            distinct_pair_counts: false,
        })
        .unwrap();

        let detail = read_table(&out);
        assert_eq!(
            detail
                .iter()
                .map(|row| row["transcript"].as_str())
                .collect::<Vec<_>>(),
            vec!["ready", "subthreshold", "absent"]
        );
        assert_eq!(detail[0]["classification"], "graph_key_ready");
        assert_eq!(detail[1]["classification"], "subthreshold");
        assert_eq!(detail[2]["classification"], "raw_read_absent");
        assert_eq!(detail[0]["raw_observed_kmer_fraction"], "1.00000000");
        assert_eq!(detail[0]["solid_transition_fraction"], "1.00000000");

        let summary = read_metrics(&summary);
        assert_eq!(summary["audit_schema_version"], "1");
        assert_eq!(summary["attribution_rows"], "4");
        assert_eq!(summary["attribution_duplicate_rows"], "1");
        assert_eq!(summary["target_transcripts"], "3");
        assert_eq!(summary["truth_records_scanned"], "4");
        assert_eq!(summary["left_records"], "2");
        assert_eq!(summary["right_records"], "1");
        assert_eq!(summary["input_records"], "3");
        assert_eq!(summary["classification_graph_key_ready"], "1");
        assert_eq!(summary["classification_subthreshold"], "1");
        assert_eq!(summary["classification_raw_read_absent"], "1");
        assert_eq!(summary["identifiability_scope"], "not_measured");
        assert_eq!(summary["full_threshold"], "0.90000000");
        assert_eq!(
            fs::read_to_string(occupied_detail_temporary).unwrap(),
            "occupied detail\n"
        );
        assert_eq!(
            fs::read_to_string(occupied_summary_temporary).unwrap(),
            "occupied summary\n"
        );
    }

    #[test]
    fn invalid_k_threshold_and_output_paths_are_rejected() {
        let base = |k, solid_count, full_threshold, out: &str, summary_out: &str| Args {
            truth: "truth.fa".into(),
            attribution_tsv: "attribution.tsv".into(),
            left: "left.fq".into(),
            right: None,
            k,
            solid_count,
            full_threshold,
            out: out.into(),
            summary_out: summary_out.into(),
            positions_out: None,
            distinct_pair_counts: false,
        };
        assert!(validate_args(&base(2, 1, 0.9, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(63, 1, 0.9, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 0, 0.9, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 1, 0.0, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 1, 1.1, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 1, f64::NAN, "out.tsv", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 1, 0.9, "same.tsv", "same.tsv")).is_err());
        assert!(validate_args(&base(3, 1, 0.9, "truth.fa", "summary.tsv")).is_err());
        assert!(validate_args(&base(3, 1, 0.9, "out.tsv", "summary.tsv")).is_ok());
        for output in [
            "truth.fa",
            "attribution.tsv",
            "left.fq",
            "out.tsv",
            "summary.tsv",
        ] {
            let mut args = base(3, 1, 0.9, "out.tsv", "summary.tsv");
            args.positions_out = Some(output.into());
            assert!(
                validate_args(&args).is_err(),
                "position output aliases {output}"
            );
        }
    }

    #[test]
    fn optional_position_counts_preserve_outputs_and_distinguish_invalid_from_absent() {
        let root = TestDir::new();
        let truth = root.join("truth.fa");
        let attribution = root.join("attribution.tsv");
        let left = root.join("left.fa");
        let right = root.join("right.fa");
        let detail = root.join("detail.tsv");
        let summary = root.join("summary.tsv");
        let positions = root.join("positions.tsv");
        fs::write(
            &truth,
            b">repeat\nAAAAAA\n>ambiguous\nAAANAAA\n>absent\nACAC\n",
        )
        .unwrap();
        fs::write(&attribution, b"transcript\tsequence_scope\nrepeat\tcomparator_full\nambiguous\treference_aligned\nabsent\tcomparator_aligned\n").unwrap();
        fs::write(&left, b">left\nAAAA\n").unwrap();
        fs::write(&right, b">right\nAAAA\n").unwrap();
        let args = |positions_out| Args {
            truth: truth.clone(),
            attribution_tsv: attribution.clone(),
            left: left.clone(),
            right: Some(right.clone()),
            k: 3,
            solid_count: 3,
            full_threshold: 0.9,
            out: detail.clone(),
            summary_out: summary.clone(),
            positions_out,
            distinct_pair_counts: false,
        };
        run(args(None)).unwrap();
        let original_detail = fs::read(&detail).unwrap();
        let original_summary = fs::read(&summary).unwrap();
        run(args(Some(positions.clone()))).unwrap();
        assert_eq!(fs::read(&detail).unwrap(), original_detail);
        assert_eq!(fs::read(&summary).unwrap(), original_summary);
        let rows = read_table(&positions);
        assert_eq!(rows.len(), 17);
        assert!(rows
            .iter()
            .all(|row| row["read_surface"] == "raw_uncorrected"));
        let repeat = rows
            .iter()
            .filter(|row| row["transcript"] == "repeat")
            .collect::<Vec<_>>();
        assert_eq!(repeat[0]["sequence_scope"], "comparator_full");
        assert_eq!(repeat[0]["kmer_occurrence_count"], "4");
        assert_eq!(repeat[0]["transition_occurrence_count"], "2");
        assert_eq!(repeat[3]["kmer_state"], "valid");
        assert_eq!(repeat[3]["transition_state"], "outside_target");
        assert_eq!(repeat[4]["kmer_occurrence_count"], "NA");
        let ambiguous = rows
            .iter()
            .filter(|row| row["transcript"] == "ambiguous")
            .collect::<Vec<_>>();
        assert_eq!(ambiguous[0]["kmer_occurrence_count"], "4");
        assert_eq!(ambiguous[1]["kmer_state"], "invalid_bases");
        assert_eq!(ambiguous[1]["kmer_occurrence_count"], "NA");
        assert_eq!(ambiguous[3]["base_valid"], "0");
        assert_eq!(ambiguous[4]["base_valid"], "1");
        let absent = rows
            .iter()
            .find(|row| row["transcript"] == "absent")
            .unwrap();
        assert_eq!(absent["kmer_state"], "valid");
        assert_eq!(absent["kmer_occurrence_count"], "0");
    }

    #[test]
    fn scope_conflicts_are_rejected_only_when_position_export_requests_scopes() {
        let root = TestDir::new();
        let attribution = root.join("attribution.tsv");
        fs::write(
            &attribution,
            b"transcript\tsequence_scope\nref\treference_full\nref\tcomparator_full\n",
        )
        .unwrap();
        let without_positions = read_attribution_targets(&attribution, false).unwrap();
        assert_eq!(without_positions.duplicate_rows, 1);
        assert!(without_positions.sequence_scopes.is_empty());
        assert!(read_attribution_targets(&attribution, true).is_err());
    }

    #[cfg(unix)]
    #[test]
    fn output_aliases_detect_symlinks_hardlinks_and_parent_normalization() {
        use std::os::unix::fs::symlink;

        let root = TestDir::new();
        let truth = root.join("truth.fa");
        let attribution = root.join("attribution.tsv");
        let left = root.join("left.fq");
        let right = root.join("right.fq");
        let detail = root.join("detail.tsv");
        let summary = root.join("summary.tsv");
        for path in [&truth, &attribution, &left, &right] {
            fs::write(path, b"input\n").unwrap();
        }
        let args = |out: PathBuf, summary_out: PathBuf| Args {
            truth: truth.clone(),
            attribution_tsv: attribution.clone(),
            left: left.clone(),
            right: Some(right.clone()),
            k: 3,
            solid_count: 1,
            full_threshold: 0.90,
            out,
            summary_out,
            positions_out: None,
            distinct_pair_counts: false,
        };

        symlink(&truth, &detail).unwrap();
        assert!(validate_args(&args(detail.clone(), summary.clone())).is_err());
        let mut position_alias = args(root.join("other-detail.tsv"), summary.clone());
        position_alias.positions_out = Some(detail.clone());
        assert!(validate_args(&position_alias).is_err());
        fs::remove_file(&detail).unwrap();

        fs::hard_link(&left, &summary).unwrap();
        assert!(validate_args(&args(detail.clone(), summary.clone())).is_err());
        let mut position_alias = args(detail.clone(), root.join("other-summary.tsv"));
        position_alias.positions_out = Some(summary.clone());
        assert!(validate_args(&position_alias).is_err());
        fs::remove_file(&summary).unwrap();

        fs::write(&detail, b"detail\n").unwrap();
        fs::hard_link(&detail, &summary).unwrap();
        assert!(validate_args(&args(detail.clone(), summary.clone())).is_err());
        fs::remove_file(&detail).unwrap();
        fs::remove_file(&summary).unwrap();

        let nested = root.join("nested");
        fs::create_dir_all(&nested).unwrap();
        assert!(validate_args(&args(nested.join("..").join("truth.fa"), summary.clone())).is_err());

        let parent_alias = root.join("nested-alias");
        symlink(&nested, &parent_alias).unwrap();
        assert!(validate_args(&args(parent_alias.join("..").join("truth.fa"), summary)).is_err());
    }

    #[test]
    fn pair_counts_deduplicate_mates_and_repeated_keys_without_changing_occurrences() {
        let root = TestDir::new();
        let truth = root.join("truth.fa");
        let attribution = root.join("attribution.tsv");
        let left = root.join("left.fa");
        let right = root.join("right.fa");
        let detail = root.join("detail.tsv");
        let summary = root.join("summary.tsv");
        let positions = root.join("positions.tsv");
        fs::write(
            &truth,
            b">repeat\nAAAAAA\n>ambiguous\nAAANAAA\n>absent\nACAC\n",
        )
        .unwrap();
        fs::write(&attribution, b"transcript\tsequence_scope\nrepeat\tcomparator_full\nambiguous\tcomparator_full\nabsent\tcomparator_full\n").unwrap();
        fs::write(&left, b">fragment-a/1\nAAAA\n>fragment-b/1\nAAAAAA\n").unwrap();
        fs::write(&right, b">fragment-a/2\nAAAA\n>fragment-b/2\nAAAAAA\n").unwrap();
        let args = |distinct_pair_counts| Args {
            truth: truth.clone(),
            attribution_tsv: attribution.clone(),
            left: left.clone(),
            right: Some(right.clone()),
            k: 3,
            solid_count: 3,
            full_threshold: 0.9,
            out: detail.clone(),
            summary_out: summary.clone(),
            positions_out: Some(positions.clone()),
            distinct_pair_counts,
        };
        run(args(false)).unwrap();
        let original_detail = fs::read(&detail).unwrap();
        let original_positions = read_table(&positions);
        let original_summary = read_metrics(&summary);
        run(args(true)).unwrap();
        assert_eq!(fs::read(&detail).unwrap(), original_detail);
        let paired_summary = read_metrics(&summary);
        for (key, value) in original_summary {
            assert_eq!(paired_summary[&key], value, "original summary metric {key}");
        }
        assert_eq!(paired_summary["input_pairs"], "2");
        let paired_positions = read_table(&positions);
        assert_eq!(paired_positions.len(), original_positions.len());
        for (before, after) in original_positions.iter().zip(&paired_positions) {
            for (key, value) in before {
                if key != "profile_schema_version" {
                    assert_eq!(after[key], *value, "original position field {key}");
                }
            }
            assert_eq!(after["profile_schema_version"], "2");
        }
        assert_eq!(paired_positions[0]["kmer_occurrence_count"], "12");
        assert_eq!(paired_positions[0]["transition_occurrence_count"], "8");
        assert_eq!(paired_positions[0]["kmer_distinct_input_pairs"], "2");
        assert_eq!(paired_positions[0]["transition_distinct_input_pairs"], "2");
        let invalid = paired_positions
            .iter()
            .find(|row| row["kmer_state"] == "invalid_bases")
            .unwrap();
        assert_eq!(invalid["kmer_distinct_input_pairs"], "NA");
        let absent = paired_positions
            .iter()
            .find(|row| row["transcript"] == "absent")
            .unwrap();
        assert_eq!(absent["kmer_distinct_input_pairs"], "0");
    }

    #[test]
    fn two_mate_occurrences_of_a_transition_are_only_one_input_pair() {
        let root = TestDir::new();
        let left = root.join("left.fa");
        let right = root.join("right.fa");
        fs::write(&left, b">pair/1\nAAAA\n").unwrap();
        fs::write(&right, b">pair/2\nTTTT\n").unwrap();
        let (_, mut kmers, mut transitions) = build_target_profiles(
            vec![TargetSequence {
                name: "target".into(),
                sequence: b"AAAA".to_vec(),
            }],
            3,
        );
        let (left_stats, right_stats, pairs) =
            scan_read_pairs(&left, &right, 3, &mut kmers, &mut transitions).unwrap();
        assert_eq!(
            (left_stats.records, right_stats.records, pairs.input_pairs),
            (1, 1, 1)
        );
        assert_eq!(transitions.counts, vec![2]);
        assert_eq!(pairs.transition_counts, vec![1]);
        assert_eq!(kmers.counts, vec![4]);
        assert_eq!(pairs.kmer_counts, vec![1]);
    }

    #[test]
    fn paired_id_and_eof_failures_preserve_existing_destinations() {
        let root = TestDir::new();
        let truth = root.join("truth.fa");
        let attribution = root.join("attribution.tsv");
        let left = root.join("left.fa");
        let right = root.join("right.fa");
        let detail = root.join("detail.tsv");
        let summary = root.join("summary.tsv");
        let positions = root.join("positions.tsv");
        fs::write(&truth, b">target\nAAAA\n").unwrap();
        fs::write(&attribution, b"transcript\ntarget\n").unwrap();
        for path in [&detail, &summary, &positions] {
            fs::write(path, b"stable\n").unwrap();
        }
        let args = || Args {
            truth: truth.clone(),
            attribution_tsv: attribution.clone(),
            left: left.clone(),
            right: Some(right.clone()),
            k: 3,
            solid_count: 2,
            full_threshold: 0.9,
            out: detail.clone(),
            summary_out: summary.clone(),
            positions_out: Some(positions.clone()),
            distinct_pair_counts: true,
        };
        fs::write(&left, b">left/1\nAAAA\n").unwrap();
        fs::write(&right, b">different/2\nAAAA\n").unwrap();
        assert!(run(args())
            .unwrap_err()
            .to_string()
            .contains("normalized mate IDs differ"));
        fs::write(&left, b">pair/1\nAAAA\n>extra/1\nAAAA\n").unwrap();
        fs::write(&right, b">pair/2\nAAAA\n").unwrap();
        assert!(run(args())
            .unwrap_err()
            .to_string()
            .contains("different record counts"));
        for path in [&detail, &summary, &positions] {
            assert_eq!(fs::read(path).unwrap(), b"stable\n");
        }
        let mut missing_positions = args();
        missing_positions.positions_out = None;
        assert!(validate_args(&missing_positions).is_err());
        let mut missing_right = args();
        missing_right.right = None;
        assert!(validate_args(&missing_right).is_err());
    }

    #[test]
    fn atomic_write_failure_preserves_destination_and_cleans_temporary_file() {
        let root = TestDir::new();
        let output = root.join("stable.tsv");
        fs::write(&output, b"stable\n").unwrap();
        let result = write_atomically(&output, "test TSV", |writer| {
            writeln!(writer, "partial")?;
            bail!("intentional test failure")
        });
        assert!(result.is_err());
        assert_eq!(fs::read_to_string(&output).unwrap(), "stable\n");
        let temporary_prefix = format!(
            "{}.tmp.{}.targeted-kmer-audit.",
            output.file_name().unwrap().to_string_lossy(),
            std::process::id()
        );
        assert!(!fs::read_dir(&root.0).unwrap().any(|entry| {
            entry
                .unwrap()
                .file_name()
                .to_string_lossy()
                .starts_with(&temporary_prefix)
        }));
    }

    fn read_table(path: &Path) -> Vec<HashMap<String, String>> {
        let text = fs::read_to_string(path).unwrap();
        let mut lines = text.lines();
        let header = lines
            .next()
            .unwrap()
            .split('\t')
            .map(str::to_string)
            .collect::<Vec<_>>();
        lines
            .map(|line| {
                header
                    .iter()
                    .cloned()
                    .zip(line.split('\t').map(str::to_string))
                    .collect()
            })
            .collect()
    }

    fn read_metrics(path: &Path) -> HashMap<String, String> {
        fs::read_to_string(path)
            .unwrap()
            .lines()
            .skip(1)
            .map(|line| {
                let (key, value) = line.split_once('\t').unwrap();
                (key.to_string(), value.to_string())
            })
            .collect()
    }
}
