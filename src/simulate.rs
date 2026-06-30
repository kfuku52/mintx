use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use clap::{Args, ValueEnum};

use crate::dna;

#[derive(Args, Debug)]
pub struct SimulateArgs {
    /// Output prefix. Creates <prefix>.transcripts.fa, <prefix>_1.fq, and <prefix>_2.fq.
    #[arg(short = 'o', long)]
    pub out_prefix: PathBuf,

    /// Number of synthetic transcripts.
    #[arg(long, default_value_t = 64)]
    pub transcripts: usize,

    /// Use transcript sequences from a FASTA file instead of generating synthetic sequences.
    #[arg(long)]
    pub transcript_fasta: Option<PathBuf>,

    /// Optional TSV: transcript_id<TAB>gene_id[<TAB>copy_group].
    #[arg(long)]
    pub gene_map: Option<PathBuf>,

    /// Optional TSV: transcript_id_or_gene_id<TAB>expression_weight.
    #[arg(long)]
    pub expression_tsv: Option<PathBuf>,

    /// Transcript simulation model.
    #[arg(long, value_enum, default_value_t = SimModel::Random)]
    pub model: SimModel,

    /// Number of genes for --model isoform.
    #[arg(long, default_value_t = 16)]
    pub genes: usize,

    /// Isoforms per gene for --model isoform.
    #[arg(long, default_value_t = 2)]
    pub isoforms_per_gene: usize,

    /// Exons per gene for --model isoform. First and last exons are constitutive.
    #[arg(long, default_value_t = 5)]
    pub exons_per_gene: usize,

    /// Minimum exon length for --model isoform.
    #[arg(long, default_value_t = 120)]
    pub exon_len_min: usize,

    /// Maximum exon length for --model isoform.
    #[arg(long, default_value_t = 320)]
    pub exon_len_max: usize,

    /// Minimum transcript length.
    #[arg(long, default_value_t = 400)]
    pub len_min: usize,

    /// Maximum transcript length.
    #[arg(long, default_value_t = 2200)]
    pub len_max: usize,

    /// Number of paired-end fragments to emit.
    #[arg(long, default_value_t = 20_000)]
    pub fragments: usize,

    /// Transcript abundance model used for fragment sampling.
    #[arg(long, value_enum, default_value_t = ExpressionModel::Uniform)]
    pub expression_model: ExpressionModel,

    /// Fold difference between highest and lowest transcript weight for --expression-model geometric.
    #[arg(long, default_value_t = 1.0)]
    pub expression_dynamic_range: f64,

    /// Read length.
    #[arg(long, default_value_t = 100)]
    pub read_len: usize,

    /// Mean fragment length. A small deterministic jitter is added.
    #[arg(long, default_value_t = 260)]
    pub frag_mean: usize,

    /// Positional fragment start bias used to model degraded RNA.
    #[arg(long, value_enum, default_value_t = PositionalBias::Uniform)]
    pub positional_bias: PositionalBias,

    /// Strength for --positional-bias. 0 disables the bias.
    #[arg(long, default_value_t = 0.0)]
    pub degradation_strength: f64,

    /// Per-base substitution error rate.
    #[arg(long, default_value_t = 0.003)]
    pub error_rate: f64,

    /// Random seed.
    #[arg(long, default_value_t = 1)]
    pub seed: u64,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
pub enum SimModel {
    /// Independent random transcripts. This preserves the original smoke model.
    Random,
    /// Genes with shared exons and cassette-exon isoforms.
    Isoform,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
pub enum ExpressionModel {
    /// Sample fragments uniformly across transcripts.
    Uniform,
    /// Assign shuffled transcript ranks with geometrically decaying weights.
    Geometric,
}

#[derive(Copy, Clone, Debug, Eq, PartialEq, ValueEnum)]
pub enum PositionalBias {
    /// Sample fragment starts uniformly across each transcript.
    Uniform,
    /// Linearly enrich starts toward the transcript 3' end.
    #[value(name = "linear-3prime", alias = "linear3prime")]
    Linear3prime,
    /// Exponentially enrich starts toward the transcript 3' end.
    #[value(name = "exponential-3prime", alias = "exponential3prime")]
    Exponential3prime,
}

#[derive(Debug, Clone)]
struct Transcript {
    name: String,
    seq: Vec<u8>,
    gene_id: Option<String>,
    copy_group: Option<String>,
    metadata: String,
}

pub fn run(args: SimulateArgs) -> Result<()> {
    if args.len_min > args.len_max {
        bail!("--len-min must be <= --len-max");
    }
    if args.exon_len_min > args.exon_len_max {
        bail!("--exon-len-min must be <= --exon-len-max");
    }
    if args.read_len == 0 || args.frag_mean < args.read_len {
        bail!("--frag-mean must be >= --read-len > 0");
    }
    if !(0.0..=1.0).contains(&args.error_rate) {
        bail!("--error-rate must be in [0, 1]");
    }
    if !args.expression_dynamic_range.is_finite() || args.expression_dynamic_range < 1.0 {
        bail!("--expression-dynamic-range must be finite and >= 1");
    }
    if !args.degradation_strength.is_finite() || args.degradation_strength < 0.0 {
        bail!("--degradation-strength must be finite and >= 0");
    }
    if args.transcripts == 0 {
        bail!("--transcripts must be greater than zero");
    }
    if args.genes == 0 {
        bail!("--genes must be greater than zero");
    }
    if args.isoforms_per_gene == 0 {
        bail!("--isoforms-per-gene must be greater than zero");
    }
    if args.exons_per_gene < 3 {
        bail!("--exons-per-gene must be at least 3 for --model isoform");
    }

    let mut rng = XorShift64::new(args.seed);
    let transcripts = make_transcripts(&args, &mut rng)?;
    let expression_weights = make_expression_weights(&args, &transcripts, &mut rng)?;
    let fragment_counts = write_reads(&args, &transcripts, &expression_weights, &mut rng)?;
    write_transcripts(
        &args.out_prefix,
        &transcripts,
        &expression_weights,
        &fragment_counts,
    )?;

    eprintln!(
        "mintx simulate: transcripts={} fragments={} read_len={}",
        transcripts.len(),
        args.fragments,
        args.read_len
    );
    Ok(())
}

fn make_transcripts(args: &SimulateArgs, rng: &mut XorShift64) -> Result<Vec<Transcript>> {
    if let Some(path) = &args.transcript_fasta {
        let mut transcripts = read_transcript_fasta(path)?;
        apply_gene_map(&mut transcripts, args.gene_map.as_deref())?;
        return Ok(transcripts);
    }
    Ok(match args.model {
        SimModel::Random => make_random_transcripts(args, rng),
        SimModel::Isoform => make_isoform_transcripts(args, rng),
    })
}

fn make_random_transcripts(args: &SimulateArgs, rng: &mut XorShift64) -> Vec<Transcript> {
    let mut transcripts = Vec::with_capacity(args.transcripts);
    for idx in 0..args.transcripts {
        let len = rng.usize_in(args.len_min, args.len_max);
        let seq = random_dna(len, rng);
        transcripts.push(Transcript {
            name: format!("tx{}", idx + 1),
            seq,
            gene_id: None,
            copy_group: None,
            metadata: format!("model=random len={len}"),
        });
    }
    transcripts
}

fn make_isoform_transcripts(args: &SimulateArgs, rng: &mut XorShift64) -> Vec<Transcript> {
    let mut transcripts = Vec::with_capacity(args.genes * args.isoforms_per_gene);
    let cassette_exons = args.exons_per_gene - 2;
    for gene_idx in 0..args.genes {
        let exons = (0..args.exons_per_gene)
            .map(|_| {
                let len = rng.usize_in(args.exon_len_min, args.exon_len_max);
                random_dna(len, rng)
            })
            .collect::<Vec<_>>();

        for iso_idx in 0..args.isoforms_per_gene {
            let included = included_exons(args.exons_per_gene, iso_idx, cassette_exons);
            let seq_len = included.iter().map(|&idx| exons[idx].len()).sum();
            let mut seq = Vec::with_capacity(seq_len);
            for &exon_idx in &included {
                seq.extend_from_slice(&exons[exon_idx]);
            }
            let exon_list = included
                .iter()
                .map(|idx| (idx + 1).to_string())
                .collect::<Vec<_>>()
                .join(",");
            transcripts.push(Transcript {
                name: format!("g{}_i{}", gene_idx + 1, iso_idx + 1),
                seq,
                gene_id: Some(format!("g{}", gene_idx + 1)),
                copy_group: Some(format!("g{}", gene_idx + 1)),
                metadata: format!(
                    "model=isoform gene=g{} isoform={} exons={} total_exons={}",
                    gene_idx + 1,
                    iso_idx + 1,
                    exon_list,
                    args.exons_per_gene
                ),
            });
        }
    }
    transcripts
}

fn read_transcript_fasta(path: &Path) -> Result<Vec<Transcript>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut transcripts = Vec::new();
    let mut current_name: Option<String> = None;
    let mut current_header = String::new();
    let mut current_seq = Vec::new();

    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            finish_fasta_record(
                &mut transcripts,
                current_name.take(),
                &current_header,
                &mut current_seq,
                path,
            )?;
            current_name = Some(first_token(header).to_string());
            current_header.clear();
            current_header.push_str(header);
            continue;
        }
        if current_name.is_none() {
            bail!("FASTA sequence before first header in {}", path.display());
        }
        append_normalized_sequence(trimmed.as_bytes(), &mut current_seq);
    }
    finish_fasta_record(
        &mut transcripts,
        current_name.take(),
        &current_header,
        &mut current_seq,
        path,
    )?;
    if transcripts.is_empty() {
        bail!("no transcripts found in {}", path.display());
    }
    Ok(transcripts)
}

fn finish_fasta_record(
    transcripts: &mut Vec<Transcript>,
    name: Option<String>,
    header: &str,
    seq: &mut Vec<u8>,
    path: &Path,
) -> Result<()> {
    let Some(name) = name else {
        return Ok(());
    };
    if seq.is_empty() {
        bail!("empty transcript {name} in {}", path.display());
    }
    let gene_id = metadata_value(header, &["gene_id", "gene"]);
    let copy_group = metadata_value(header, &["copy_group", "paralog_group", "gene_family"]);
    transcripts.push(Transcript {
        name,
        seq: std::mem::take(seq),
        gene_id,
        copy_group,
        metadata: format!("model=real source={}", path.display()),
    });
    Ok(())
}

fn first_token(text: &str) -> &str {
    text.split_whitespace().next().unwrap_or(text)
}

fn append_normalized_sequence(raw: &[u8], seq: &mut Vec<u8>) {
    for &base in raw {
        match base {
            b'A' | b'a' => seq.push(b'A'),
            b'C' | b'c' => seq.push(b'C'),
            b'G' | b'g' => seq.push(b'G'),
            b'T' | b't' | b'U' | b'u' => seq.push(b'T'),
            b'N' | b'n' => seq.push(b'N'),
            _ => {}
        }
    }
}

fn metadata_value(header: &str, keys: &[&str]) -> Option<String> {
    for field in header.split_whitespace().skip(1) {
        let Some((key, value)) = field.split_once('=') else {
            continue;
        };
        if keys.iter().any(|candidate| *candidate == key) && !value.is_empty() {
            return Some(value.to_string());
        }
    }
    None
}

fn apply_gene_map(transcripts: &mut [Transcript], path: Option<&Path>) -> Result<()> {
    let Some(path) = path else {
        return Ok(());
    };
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut metadata = HashMap::new();
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let fields = trimmed.split_whitespace().collect::<Vec<_>>();
        if fields.len() < 2 {
            bail!(
                "expected transcript_id and gene_id at {}:{}",
                path.display(),
                line_no + 1
            );
        }
        if is_gene_map_header(&fields) {
            continue;
        }
        metadata.insert(
            fields[0].to_string(),
            (
                fields[1].to_string(),
                fields.get(2).map(|value| (*value).to_string()),
            ),
        );
    }
    for transcript in transcripts {
        if let Some((gene_id, copy_group)) = metadata.get(&transcript.name) {
            transcript.gene_id = Some(gene_id.clone());
            transcript.copy_group = copy_group.clone();
        }
    }
    Ok(())
}

fn is_gene_map_header(fields: &[&str]) -> bool {
    matches!(
        fields.first().copied(),
        Some("transcript") | Some("transcript_id") | Some("tx") | Some("tx_id")
    )
}

fn read_expression_tsv(path: &Path) -> Result<HashMap<String, f64>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let reader = BufReader::new(file);
    let mut expression = HashMap::new();
    for (line_no, line) in reader.lines().enumerate() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let fields = trimmed.split_whitespace().collect::<Vec<_>>();
        if fields.len() < 2 {
            bail!(
                "expected id and expression weight at {}:{}",
                path.display(),
                line_no + 1
            );
        }
        let Ok(weight) = fields[1].parse::<f64>() else {
            if is_expression_header(&fields) {
                continue;
            }
            bail!(
                "invalid expression weight {:?} at {}:{}",
                fields[1],
                path.display(),
                line_no + 1
            );
        };
        if !weight.is_finite() || weight < 0.0 {
            bail!(
                "expression weight must be finite and >= 0 at {}:{}",
                path.display(),
                line_no + 1
            );
        }
        expression.insert(fields[0].to_string(), weight);
    }
    Ok(expression)
}

fn is_expression_header(fields: &[&str]) -> bool {
    matches!(
        fields.first().copied(),
        Some("transcript") | Some("transcript_id") | Some("gene") | Some("gene_id") | Some("id")
    )
}

fn included_exons(exons_per_gene: usize, iso_idx: usize, cassette_exons: usize) -> Vec<usize> {
    let mut included = Vec::with_capacity(exons_per_gene);
    for exon_idx in 0..exons_per_gene {
        let is_terminal = exon_idx == 0 || exon_idx + 1 == exons_per_gene;
        let skip = !is_terminal && iso_idx > 0 && exon_idx == 1 + ((iso_idx - 1) % cassette_exons);
        if !skip {
            included.push(exon_idx);
        }
    }
    included
}

fn random_dna(len: usize, rng: &mut XorShift64) -> Vec<u8> {
    (0..len)
        .map(|_| dna::BASES[rng.usize_in(0, 3)])
        .collect::<Vec<_>>()
}

fn make_expression_weights(
    args: &SimulateArgs,
    transcripts: &[Transcript],
    rng: &mut XorShift64,
) -> Result<Vec<f64>> {
    let mut weights = match args.expression_model {
        ExpressionModel::Uniform => vec![1.0; transcripts.len()],
        ExpressionModel::Geometric => {
            geometric_expression_weights(transcripts.len(), args.expression_dynamic_range, rng)
        }
    };

    if let Some(path) = &args.expression_tsv {
        let expression = read_expression_tsv(path)?;
        for (idx, transcript) in transcripts.iter().enumerate() {
            if let Some(weight) = expression.get(&transcript.name) {
                weights[idx] = *weight;
            } else if let Some(gene_id) = &transcript.gene_id {
                if let Some(weight) = expression.get(gene_id) {
                    weights[idx] = *weight;
                }
            }
        }
    }
    Ok(weights)
}

fn geometric_expression_weights(
    transcripts: usize,
    dynamic_range: f64,
    rng: &mut XorShift64,
) -> Vec<f64> {
    if transcripts == 0 {
        return Vec::new();
    }
    if transcripts == 1 || dynamic_range <= 1.0 {
        return vec![1.0; transcripts];
    }

    let mut ranks = (0..transcripts).collect::<Vec<_>>();
    shuffle(&mut ranks, rng);
    let log_range = dynamic_range.ln();
    let denom = transcripts.saturating_sub(1) as f64;
    let mut weights = vec![0.0; transcripts];
    for (rank, transcript_idx) in ranks.into_iter().enumerate() {
        weights[transcript_idx] = (-log_range * rank as f64 / denom).exp();
    }
    weights
}

fn shuffle(values: &mut [usize], rng: &mut XorShift64) {
    for idx in (1..values.len()).rev() {
        let swap_idx = rng.usize_in(0, idx);
        values.swap(idx, swap_idx);
    }
}

fn expression_fractions(weights: &[f64]) -> Vec<f64> {
    let total = weights.iter().copied().sum::<f64>();
    if total <= f64::EPSILON {
        return vec![0.0; weights.len()];
    }
    weights.iter().map(|weight| weight / total).collect()
}

fn write_transcripts(
    prefix: &Path,
    transcripts: &[Transcript],
    weights: &[f64],
    fragment_counts: &[usize],
) -> Result<()> {
    let path = prefix.with_extension("transcripts.fa");
    let file =
        File::create(&path).with_context(|| format!("failed to create {}", path.display()))?;
    let mut writer = BufWriter::new(file);
    let fractions = expression_fractions(weights);
    let observed_fragments = fragment_counts.iter().copied().sum::<usize>();
    for (idx, transcript) in transcripts.iter().enumerate() {
        let fragment_count = fragment_counts.get(idx).copied().unwrap_or(0);
        let fragment_fraction = if observed_fragments == 0 {
            0.0
        } else {
            fragment_count as f64 / observed_fragments as f64
        };
        writeln!(
            writer,
            ">{} len={} expression_weight={:.6} expression_fraction={:.8} fragment_count={} fragment_fraction={:.8} gene_id={} copy_group={} {}",
            transcript.name,
            transcript.seq.len(),
            weights.get(idx).copied().unwrap_or(0.0),
            fractions.get(idx).copied().unwrap_or(0.0),
            fragment_count,
            fragment_fraction,
            transcript.gene_id.as_deref().unwrap_or("."),
            transcript.copy_group.as_deref().unwrap_or("."),
            transcript.metadata
        )?;
        for chunk in transcript.seq.chunks(80) {
            writer.write_all(chunk)?;
            writer.write_all(b"\n")?;
        }
    }
    Ok(())
}

fn write_reads(
    args: &SimulateArgs,
    transcripts: &[Transcript],
    expression_weights: &[f64],
    rng: &mut XorShift64,
) -> Result<Vec<usize>> {
    let left_path = args.out_prefix.with_extension("").with_file_name(format!(
        "{}_1.fq",
        args.out_prefix
            .file_name()
            .and_then(|x| x.to_str())
            .unwrap_or("sim")
    ));
    let right_path = args.out_prefix.with_extension("").with_file_name(format!(
        "{}_2.fq",
        args.out_prefix
            .file_name()
            .and_then(|x| x.to_str())
            .unwrap_or("sim")
    ));
    let mut left = BufWriter::new(
        File::create(&left_path)
            .with_context(|| format!("failed to create {}", left_path.display()))?,
    );
    let mut right = BufWriter::new(
        File::create(&right_path)
            .with_context(|| format!("failed to create {}", right_path.display()))?,
    );

    let min_fragment_len = args.frag_mean.max(args.read_len);
    let sample_weights = transcripts
        .iter()
        .zip(expression_weights.iter().copied())
        .map(|(transcript, weight)| {
            if transcript.seq.len() < min_fragment_len {
                0.0
            } else {
                weight.max(0.0)
            }
        })
        .collect::<Vec<_>>();
    if sample_weights.iter().all(|weight| *weight <= f64::EPSILON) {
        bail!("no transcript is long enough for the requested read/fragment length");
    }

    let mut fragment_counts = vec![0_usize; transcripts.len()];
    for frag_id in 0..args.fragments {
        let tx_id = sample_weighted_index(&sample_weights, rng);
        fragment_counts[tx_id] += 1;
        let tx = &transcripts[tx_id].seq;
        let jitter = rng.usize_in(0, args.read_len);
        let frag_len = (args.frag_mean + jitter).min(tx.len());
        let start = sample_fragment_start(
            tx.len(),
            frag_len,
            args.positional_bias,
            args.degradation_strength,
            rng,
        );
        let frag = &tx[start..start + frag_len];

        let mut r1 = frag[..args.read_len].to_vec();
        let mut r2 = dna::revcomp(&frag[frag_len - args.read_len..]);
        mutate(&mut r1, args.error_rate, rng);
        mutate(&mut r2, args.error_rate, rng);
        write_fastq(&mut left, frag_id, "/1", &r1)?;
        write_fastq(&mut right, frag_id, "/2", &r2)?;
    }

    Ok(fragment_counts)
}

fn sample_fragment_start(
    transcript_len: usize,
    frag_len: usize,
    bias: PositionalBias,
    strength: f64,
    rng: &mut XorShift64,
) -> usize {
    let max_start = transcript_len.saturating_sub(frag_len);
    if max_start == 0 || strength <= f64::EPSILON || bias == PositionalBias::Uniform {
        return rng.usize_in(0, max_start);
    }
    let u = rng.f64().clamp(0.0, 1.0 - f64::EPSILON);
    let x = match bias {
        PositionalBias::Uniform => u,
        PositionalBias::Linear3prime => {
            let total = 1.0 + 0.5 * strength;
            ((1.0 + 2.0 * strength * u * total).sqrt() - 1.0) / strength
        }
        PositionalBias::Exponential3prime => ((1.0 + u * (strength.exp() - 1.0)).ln()) / strength,
    };
    ((x.clamp(0.0, 1.0) * max_start as f64).round() as usize).min(max_start)
}

fn sample_weighted_index(weights: &[f64], rng: &mut XorShift64) -> usize {
    let total = weights.iter().copied().sum::<f64>();
    if total <= f64::EPSILON {
        return 0;
    }
    let mut target = rng.f64() * total;
    for (idx, weight) in weights.iter().enumerate() {
        target -= *weight;
        if target <= 0.0 {
            return idx;
        }
    }
    weights.len().saturating_sub(1)
}

fn mutate(seq: &mut [u8], error_rate: f64, rng: &mut XorShift64) {
    for base in seq {
        if rng.f64() < error_rate {
            let old = *base;
            loop {
                let new_base = dna::BASES[rng.usize_in(0, 3)];
                if new_base != old {
                    *base = new_base;
                    break;
                }
            }
        }
    }
}

fn write_fastq<W: Write>(writer: &mut W, id: usize, suffix: &str, seq: &[u8]) -> Result<()> {
    writeln!(writer, "@read{}{}", id + 1, suffix)?;
    writer.write_all(seq)?;
    writer.write_all(b"\n+\n")?;
    for _ in seq {
        writer.write_all(b"I")?;
    }
    writer.write_all(b"\n")?;
    Ok(())
}

struct XorShift64 {
    state: u64,
}

impl XorShift64 {
    fn new(seed: u64) -> Self {
        Self { state: seed.max(1) }
    }

    fn next(&mut self) -> u64 {
        let mut x = self.state;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.state = x;
        x
    }

    fn usize_in(&mut self, min: usize, max: usize) -> usize {
        if min == max {
            return min;
        }
        min + (self.next() as usize % (max - min + 1))
    }

    fn f64(&mut self) -> f64 {
        const SCALE: f64 = 1.0 / (u64::MAX as f64);
        self.next() as f64 * SCALE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isoform_model_keeps_terminal_exons_and_skips_cassettes() {
        assert_eq!(included_exons(5, 0, 3), vec![0, 1, 2, 3, 4]);
        assert_eq!(included_exons(5, 1, 3), vec![0, 2, 3, 4]);
        assert_eq!(included_exons(5, 2, 3), vec![0, 1, 3, 4]);
        assert_eq!(included_exons(5, 3, 3), vec![0, 1, 2, 4]);
    }

    #[test]
    fn isoform_model_generates_expected_transcript_count() {
        let args = SimulateArgs {
            out_prefix: PathBuf::from("unused"),
            transcripts: 1,
            transcript_fasta: None,
            gene_map: None,
            expression_tsv: None,
            model: SimModel::Isoform,
            genes: 3,
            isoforms_per_gene: 2,
            exons_per_gene: 5,
            exon_len_min: 20,
            exon_len_max: 20,
            len_min: 100,
            len_max: 100,
            fragments: 1,
            expression_model: ExpressionModel::Uniform,
            expression_dynamic_range: 1.0,
            read_len: 10,
            frag_mean: 20,
            positional_bias: PositionalBias::Uniform,
            degradation_strength: 0.0,
            error_rate: 0.0,
            seed: 1,
        };
        let mut rng = XorShift64::new(args.seed);
        let transcripts = make_transcripts(&args, &mut rng).unwrap();

        assert_eq!(transcripts.len(), 6);
        assert!(transcripts[0].metadata.contains("model=isoform"));
        assert!(transcripts[0].seq.len() > transcripts[1].seq.len());
    }

    #[test]
    fn real_transcript_input_uses_gene_map_and_expression_tsv() {
        let temp_dir =
            std::env::temp_dir().join(format!("mintx_real_sim_test_{}", std::process::id()));
        std::fs::create_dir_all(&temp_dir).unwrap();
        let fasta = temp_dir.join("tx.fa");
        let gene_map = temp_dir.join("genes.tsv");
        let expression = temp_dir.join("expr.tsv");
        std::fs::write(&fasta, b">tx1 gene_id=old\nAACGUU\n>tx2\nNNNACG\n").unwrap();
        std::fs::write(
            &gene_map,
            b"transcript_id gene_id copy_group\ntx1 geneA dupA\ntx2 geneA dupA\n",
        )
        .unwrap();
        std::fs::write(&expression, b"id weight\ngeneA 4.0\ntx2 9.0\n").unwrap();

        let args = SimulateArgs {
            out_prefix: temp_dir.join("out"),
            transcripts: 1,
            transcript_fasta: Some(fasta),
            gene_map: Some(gene_map),
            expression_tsv: Some(expression),
            model: SimModel::Random,
            genes: 1,
            isoforms_per_gene: 1,
            exons_per_gene: 3,
            exon_len_min: 20,
            exon_len_max: 20,
            len_min: 100,
            len_max: 100,
            fragments: 1,
            expression_model: ExpressionModel::Uniform,
            expression_dynamic_range: 1.0,
            read_len: 3,
            frag_mean: 4,
            positional_bias: PositionalBias::Uniform,
            degradation_strength: 0.0,
            error_rate: 0.0,
            seed: 1,
        };
        let mut rng = XorShift64::new(args.seed);
        let transcripts = make_transcripts(&args, &mut rng).unwrap();
        let weights = make_expression_weights(&args, &transcripts, &mut rng).unwrap();

        assert_eq!(transcripts.len(), 2);
        assert_eq!(transcripts[0].seq, b"AACGTT");
        assert_eq!(transcripts[0].gene_id.as_deref(), Some("geneA"));
        assert_eq!(transcripts[1].copy_group.as_deref(), Some("dupA"));
        assert_eq!(weights, vec![4.0, 9.0]);
        std::fs::remove_dir_all(temp_dir).ok();
    }

    #[test]
    fn truth_fasta_reports_observed_fragment_counts() {
        let temp_dir =
            std::env::temp_dir().join(format!("mintx_fragment_count_test_{}", std::process::id()));
        std::fs::create_dir_all(&temp_dir).unwrap();
        let fasta = temp_dir.join("tx.fa");
        std::fs::write(
            &fasta,
            format!(
                ">tx1 gene_id=g1\n{}\n>tx2 gene_id=g2\n{}\n",
                "ACGT".repeat(80),
                "TGCA".repeat(80)
            ),
        )
        .unwrap();

        let args = SimulateArgs {
            out_prefix: temp_dir.join("out"),
            transcripts: 1,
            transcript_fasta: Some(fasta),
            gene_map: None,
            expression_tsv: None,
            model: SimModel::Random,
            genes: 1,
            isoforms_per_gene: 1,
            exons_per_gene: 3,
            exon_len_min: 20,
            exon_len_max: 20,
            len_min: 100,
            len_max: 100,
            fragments: 25,
            expression_model: ExpressionModel::Uniform,
            expression_dynamic_range: 1.0,
            read_len: 10,
            frag_mean: 20,
            positional_bias: PositionalBias::Uniform,
            degradation_strength: 0.0,
            error_rate: 0.0,
            seed: 19,
        };
        run(args).unwrap();

        let truth = std::fs::read_to_string(temp_dir.join("out.transcripts.fa")).unwrap();
        let total_fragments = truth
            .lines()
            .filter(|line| line.starts_with('>'))
            .map(|line| {
                line.split_whitespace()
                    .find_map(|field| field.strip_prefix("fragment_count="))
                    .unwrap()
                    .parse::<usize>()
                    .unwrap()
            })
            .sum::<usize>();
        assert_eq!(total_fragments, 25);
        assert!(truth.contains("fragment_fraction="));
        std::fs::remove_dir_all(temp_dir).ok();
    }

    #[test]
    fn degradation_bias_enriches_three_prime_fragment_starts() {
        let mut uniform_rng = XorShift64::new(23);
        let mut biased_rng = XorShift64::new(23);
        let mut uniform_sum = 0_usize;
        let mut biased_sum = 0_usize;
        for _ in 0..4096 {
            uniform_sum +=
                sample_fragment_start(1000, 100, PositionalBias::Uniform, 0.0, &mut uniform_rng);
            biased_sum += sample_fragment_start(
                1000,
                100,
                PositionalBias::Exponential3prime,
                3.0,
                &mut biased_rng,
            );
        }

        assert!(biased_sum > uniform_sum + 4096 * 150);
    }

    #[test]
    fn geometric_expression_weights_span_requested_range() {
        let mut rng = XorShift64::new(7);
        let weights = geometric_expression_weights(6, 64.0, &mut rng);
        let min = weights.iter().copied().fold(f64::INFINITY, f64::min);
        let max = weights.iter().copied().fold(0.0_f64, f64::max);

        assert_eq!(weights.len(), 6);
        assert!((max / min - 64.0).abs() < 1e-9);
    }

    #[test]
    fn weighted_sampler_ignores_zero_weight_transcripts() {
        let mut rng = XorShift64::new(11);
        for _ in 0..32 {
            assert_eq!(sample_weighted_index(&[0.0, 3.0, 0.0], &mut rng), 1);
        }
    }
}
