use std::cmp::Ordering;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet, VecDeque};
use std::fmt;
use std::hash::{Hash, Hasher};
use std::iter::FusedIterator;
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use anyhow::Result;
use mintx_cdbg::{OrientedUnitig, UnitigGraph};
use mintx_evidence::{EvidenceClass, EvidenceHypergraph};
use mintx_kmer::reverse_complement_sequence;

const MAX_PHASE_CONTEXT_UNITIGS: usize = 4;
// Paired fragments are bounded to 16 graph hops by the v2 defaults.  Keeping a
// substantially larger context here preserves the complete ordinary fragment
// witness while still bounding pathological long-read/index growth.
const MAX_WITNESS_CONTEXT_UNITIGS: usize = 64;

#[derive(Debug, Clone, Copy)]
pub struct InferOptions {
    pub threads: usize,
    pub min_len: usize,
    pub dominant_edge_min_support: u32,
    pub dominant_edge_ratio: f64,
    pub coverage_fallback_min: f32,
    pub coverage_fallback_ratio: f64,
    pub max_extension_unitigs: usize,
    pub max_path_variants: usize,
    pub whole_path_witness: bool,
    pub ambiguous_pair_max_hops: usize,
    pub ambiguous_pair_max_bases: usize,
    pub component_flow: bool,
    pub component_flow_min_coverage: f32,
    pub component_flow_max_paths: usize,
    pub component_flow_max_non_dominant: usize,
    pub component_flow_max_unsupported: usize,
    pub joint_path_cover: bool,
    pub joint_path_cover_min_unique_support: u32,
    pub em_iterations: usize,
    pub competitive_prune_min_abundance: f64,
}

impl Default for InferOptions {
    fn default() -> Self {
        Self {
            threads: 1,
            min_len: 200,
            dominant_edge_min_support: 2,
            dominant_edge_ratio: 1.5,
            coverage_fallback_min: 0.0,
            coverage_fallback_ratio: 2.0,
            max_extension_unitigs: 256,
            max_path_variants: 1,
            whole_path_witness: false,
            ambiguous_pair_max_hops: 16,
            ambiguous_pair_max_bases: 700,
            component_flow: false,
            component_flow_min_coverage: 1.0,
            component_flow_max_paths: 16_384,
            component_flow_max_non_dominant: 6,
            component_flow_max_unsupported: 4,
            joint_path_cover: false,
            joint_path_cover_min_unique_support: 2,
            em_iterations: 50,
            competitive_prune_min_abundance: 0.0,
        }
    }
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum ConfidenceTier {
    High,
    Discovery,
    Fragment,
}

impl ConfidenceTier {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::High => "high",
            Self::Discovery => "discovery",
            Self::Fragment => "fragment",
        }
    }
}

#[derive(Debug, Clone)]
pub struct Transcript {
    pub path: Vec<OrientedUnitig>,
    pub sequence: Vec<u8>,
    pub tier: ConfidenceTier,
    pub confidence: f64,
    pub read_support: u32,
    pub pair_support: u32,
    pub long_support: u32,
    pub ambiguous_transitions: usize,
    pub min_ambiguous_transition_support: u32,
    pub non_dominant_transitions: usize,
    pub unsupported_ambiguous_transitions: usize,
    pub abundance: f64,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct InferenceStats {
    pub safe_candidates: usize,
    pub evidence_candidates: usize,
    pub ambiguous_pair_candidates: usize,
    pub coverage_flow_candidates: usize,
    pub flow_candidates: usize,
    pub path_candidates: usize,
    pub deduplicated_candidates: usize,
    pub equivalence_classes: usize,
    pub competitively_pruned_candidates: usize,
    pub witness_index_nodes: usize,
    pub witness_index_bytes: usize,
    pub phase_index_ms: u128,
    pub path_extension_ms: u128,
    pub path_dedup_ms: u128,
    pub materialization_ms: u128,
    pub abundance_ms: u128,
}

#[derive(Debug, Default)]
pub struct InferenceResult {
    pub transcripts: Vec<Transcript>,
    pub stats: InferenceStats,
}

pub fn infer(
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
    k: usize,
    options: InferOptions,
) -> Result<InferenceResult> {
    infer_impl(graph, evidence, k, options, false, None, 0)
}

/// Experimental phase-origin preservation while nominating alternative paths.
/// Every informative edge-pair footprint must have a compatible paired/long Class.
/// The explicit fragment limit bounds minimum marker span, not physical FR proof.
/// Class observations constrain hypotheses; they are not physical-fragment certificates.
/// The ordinary `infer` entrypoint and its options remain unchanged.
pub fn infer_with_phase_origin_preservation(
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
    k: usize,
    options: InferOptions,
    max_pair_fragment_bases: usize,
) -> Result<InferenceResult> {
    anyhow::ensure!(
        options.whole_path_witness && options.component_flow && options.max_path_variants > 1,
        "phase-origin preservation requires whole-path witnesses and component-flow alternatives"
    );
    anyhow::ensure!(
        max_pair_fragment_bases > 0,
        "phase-origin fragment limit must be positive"
    );
    infer_impl(
        graph,
        evidence,
        k,
        options,
        true,
        None,
        max_pair_fragment_bases,
    )
}

/// Restrict paths that traverse newly retained local recovery unitigs.
/// Local retention support cannot authorize an unsupported ambiguous join.
/// Existing inference entrypoints and all unguarded paths keep their gates.
pub fn infer_with_recovery_guard(
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
    k: usize,
    options: InferOptions,
    preserve_phase_origins: bool,
    strict_ambiguity_unitigs: &HashSet<usize>,
    max_pair_fragment_bases: usize,
) -> Result<InferenceResult> {
    anyhow::ensure!(
        !preserve_phase_origins
            || (options.whole_path_witness
                && options.component_flow
                && options.max_path_variants > 1),
        "phase-origin preservation requires whole-path witnesses and component-flow alternatives"
    );
    anyhow::ensure!(
        !preserve_phase_origins || max_pair_fragment_bases > 0,
        "phase-origin fragment limit must be positive"
    );
    anyhow::ensure!(
        strict_ambiguity_unitigs
            .iter()
            .all(|&id| id < graph.store.len()),
        "recovery guard references an absent unitig"
    );
    infer_impl(
        graph,
        evidence,
        k,
        options,
        preserve_phase_origins,
        (!strict_ambiguity_unitigs.is_empty()).then_some(strict_ambiguity_unitigs),
        max_pair_fragment_bases,
    )
}

fn recovery_path_allowed<P: UnitigPathView + ?Sized>(
    path: &P,
    graph: &UnitigGraph,
    phase: &PhaseIndex,
    options: InferOptions,
    strict: Option<&HashSet<usize>>,
) -> bool {
    let Some(strict) = strict else {
        return true;
    };
    !(0..path.unitig_len()).any(|index| strict.contains(&path.unitig_at(index).id))
        || path_transition_evidence(
            path,
            graph,
            phase,
            options.dominant_edge_min_support,
            options.dominant_edge_ratio,
        )
        .unsupported
            == 0
}

fn infer_impl(
    graph: &UnitigGraph,
    evidence: &EvidenceHypergraph,
    k: usize,
    options: InferOptions,
    preserve_phase_origins: bool,
    strict_ambiguity_unitigs: Option<&HashSet<usize>>,
    max_pair_fragment_bases: usize,
) -> Result<InferenceResult> {
    let phase_index_started = Instant::now();
    let enable_whole_path =
        options.whole_path_witness && options.component_flow && options.max_path_variants > 1;
    let mut phase_index = PhaseIndex::build(evidence, enable_whole_path);
    if preserve_phase_origins {
        phase_index.origins = Some(Arc::new(PhaseOriginIndex::build(
            graph,
            evidence,
            k,
            max_pair_fragment_bases,
        )?));
    }
    let local_phase_index = phase_index.without_witnesses();
    let witness_index_nodes = phase_index.witnesses.nodes.len();
    let witness_index_bytes = phase_index.witnesses.memory_bytes();
    let phase_index_ms = phase_index_started.elapsed().as_millis();
    let path_extension_started = Instant::now();
    let mut candidates = Vec::<Candidate>::new();
    for path in safe_paths(graph) {
        if !recovery_path_allowed(
            &path,
            graph,
            &phase_index,
            options,
            strict_ambiguity_unitigs,
        ) {
            continue;
        }
        candidates.push(Candidate {
            path: path.into(),
            safe: true,
            evidence_supported: false,
            confidence_base: 2.0,
            read_support: 0,
            pair_support: 0,
            long_support: 0,
        });
    }
    let safe_candidates = candidates.len();
    let mut expansion_options = options;
    if options.component_flow && options.max_path_variants > 1 {
        // Generate alternatives from every branch above the support floor.  Dominance is
        // still used for the preserved single-path walk and later becomes an explicit
        // path-risk feature, instead of hiding low-abundance isoforms before selection.
        expansion_options.dominant_edge_ratio = f64::INFINITY;
    }
    let mut evidence_pool =
        build_evidence_candidates(&evidence.classes, graph, &phase_index, expansion_options)?;
    let ambiguous_pair_candidates = if options.component_flow && options.max_path_variants > 1 {
        let pair_candidates =
            build_ambiguous_pair_candidates(evidence, graph, &phase_index, k, expansion_options);
        let count = pair_candidates.len();
        evidence_pool.extend(pair_candidates);
        count
    } else {
        0
    };
    let coverage_flow_candidates = if options.component_flow && options.max_path_variants > 1 {
        let flow_paths = build_coverage_flow_candidates(graph, &phase_index, k, options);
        let count = flow_paths.len();
        evidence_pool.extend(flow_paths);
        count
    } else {
        0
    };
    if strict_ambiguity_unitigs.is_some() {
        evidence_pool.retain(|candidate| {
            recovery_path_allowed(
                &candidate.path,
                graph,
                &phase_index,
                options,
                strict_ambiguity_unitigs,
            )
        });
    }
    if let Some(origins) = &phase_index.origins {
        origins.check_bounds()?;
    }
    let evidence_candidates = evidence_pool.len();
    // Whole-path witnesses are used only while generating nominations. The
    // conservative baseline and transition-risk calculations use short support.
    phase_index.witnesses = Arc::new(WitnessIndex::default());
    let evidence_pool = if options.component_flow && options.max_path_variants > 1 {
        let mut baseline_options = options;
        baseline_options.max_path_variants = 1;
        baseline_options.component_flow = false;
        let mut baseline = deduplicate_path_candidates(build_evidence_candidates(
            &evidence.classes,
            graph,
            &local_phase_index,
            baseline_options,
        )?);
        if strict_ambiguity_unitigs.is_some() {
            baseline.retain(|candidate| {
                recovery_path_allowed(
                    &candidate.path,
                    graph,
                    &phase_index,
                    options,
                    strict_ambiguity_unitigs,
                )
            });
        }
        select_component_flow_alternatives(
            baseline,
            evidence_pool,
            evidence,
            graph,
            &phase_index,
            k,
            options,
        )?
    } else {
        evidence_pool
    };
    if let Some(origins) = &phase_index.origins {
        origins.check_bounds()?;
    }
    let flow_candidates = evidence_pool.len();
    candidates.extend(evidence_pool);
    let path_extension_ms = path_extension_started.elapsed().as_millis();
    let path_dedup_started = Instant::now();
    let candidates = deduplicate_path_candidates(candidates);
    let path_candidates = candidates.len();
    let path_dedup_ms = path_dedup_started.elapsed().as_millis();

    let materialization_started = Instant::now();
    let mut by_sequence = HashMap::<Vec<u8>, Transcript>::new();
    // The pre-filter statistic counts distinct sequences of every length.
    // Short ones cannot merge with a retained transcript, so keep only keys.
    let mut short_sequences = HashSet::new();
    for candidate in candidates {
        if candidate.path.is_empty() {
            continue;
        }
        let path = candidate.path.into_vec();
        let sequence = graph.materialize_path(&path, k)?;
        let reverse = reverse_complement_sequence(&sequence);
        if sequence.len() < options.min_len {
            short_sequences.insert(sequence.min(reverse));
            continue;
        }
        let (sequence, path) = if reverse < sequence {
            (
                reverse,
                path.iter().rev().map(|unitig| unitig.reverse()).collect(),
            )
        } else {
            (sequence, path)
        };
        let transition_evidence = path_transition_evidence(
            &path,
            graph,
            &phase_index,
            options.dominant_edge_min_support,
            options.dominant_edge_ratio,
        );
        let ambiguous_transitions = transition_evidence.ambiguous;
        let tier = if candidate.safe && ambiguous_transitions == 0 {
            ConfidenceTier::High
        } else if candidate.evidence_supported {
            ConfidenceTier::Discovery
        } else {
            ConfidenceTier::Fragment
        };
        let confidence = confidence_from_base(candidate.confidence_base, ambiguous_transitions);
        let transcript = Transcript {
            path,
            // The map key owns the sequence until duplicate paths are merged.
            sequence: Vec::new(),
            tier,
            confidence,
            read_support: candidate.read_support,
            pair_support: candidate.pair_support,
            long_support: candidate.long_support,
            ambiguous_transitions,
            min_ambiguous_transition_support: transition_evidence.min_support,
            non_dominant_transitions: transition_evidence.non_dominant,
            unsupported_ambiguous_transitions: transition_evidence.unsupported,
            abundance: 0.0,
        };
        by_sequence
            .entry(sequence)
            .and_modify(|existing| merge_transcript(existing, &transcript))
            .or_insert(transcript);
    }
    let materialization_ms = materialization_started.elapsed().as_millis();
    let deduplicated_candidates = by_sequence.len() + short_sequences.len();
    drop(short_sequences);
    // Materialized transcripts own their paths; EM reads only evidence classes.
    drop(local_phase_index);
    drop(phase_index);
    let mut transcripts = by_sequence
        .into_iter()
        .map(|(sequence, mut transcript)| {
            transcript.sequence = sequence;
            transcript
        })
        .collect::<Vec<_>>();
    let abundance_started = Instant::now();
    let equivalence_classes = fit_abundances(&mut transcripts, evidence, options.em_iterations);
    let competitively_pruned_candidates =
        prune_competitively_unexplained(&mut transcripts, options.competitive_prune_min_abundance);
    let abundance_ms = abundance_started.elapsed().as_millis();
    transcripts.sort_by(|left, right| {
        tier_rank(left.tier)
            .cmp(&tier_rank(right.tier))
            .then_with(|| right.confidence.total_cmp(&left.confidence))
            .then_with(|| right.sequence.len().cmp(&left.sequence.len()))
            .then_with(|| left.sequence.cmp(&right.sequence))
    });
    Ok(InferenceResult {
        transcripts,
        stats: InferenceStats {
            safe_candidates,
            evidence_candidates,
            ambiguous_pair_candidates,
            coverage_flow_candidates,
            flow_candidates,
            path_candidates,
            deduplicated_candidates,
            equivalence_classes,
            competitively_pruned_candidates,
            witness_index_nodes,
            witness_index_bytes,
            phase_index_ms,
            path_extension_ms,
            path_dedup_ms,
            materialization_ms,
            abundance_ms,
        },
    })
}

#[derive(Debug, Clone)]
struct Candidate {
    path: CandidatePath,
    safe: bool,
    evidence_supported: bool,
    confidence_base: f64,
    read_support: u32,
    pair_support: u32,
    long_support: u32,
}

const MAX_NARROW_UNITIG_ID: usize = (u32::MAX >> 1) as usize;

// Storage is private to nominated candidates. Seeds, graph walks, evidence and
// public transcript paths keep their original OrientedUnitig representation.
#[derive(Clone)]
enum CandidatePath {
    Narrow(Vec<u32>),
    Wide(Vec<OrientedUnitig>),
}

impl Default for CandidatePath {
    fn default() -> Self {
        Self::Narrow(Vec::new())
    }
}

impl From<Vec<OrientedUnitig>> for CandidatePath {
    fn from(path: Vec<OrientedUnitig>) -> Self {
        if path.iter().any(|unitig| unitig.id > MAX_NARROW_UNITIG_ID) {
            return Self::Wide(path);
        }
        // Allocate a fresh word buffer: retaining spare wide allocation would
        // defeat the lifetime reduction even when the logical elements shrink.
        let mut words = Vec::with_capacity(path.len());
        for unitig in path {
            words.push(((unitig.id as u32) << 1) | u32::from(unitig.forward));
        }
        Self::Narrow(words)
    }
}

impl CandidatePath {
    #[inline]
    fn decode(word: u32) -> OrientedUnitig {
        OrientedUnitig {
            id: (word >> 1) as usize,
            forward: word & 1 != 0,
        }
    }

    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Narrow(path) => path.len(),
            Self::Wide(path) => path.len(),
        }
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    fn iter(&self) -> CandidatePathIter<'_> {
        match self {
            Self::Narrow(path) => CandidatePathIter::Narrow(path.iter()),
            Self::Wide(path) => CandidatePathIter::Wide(path.iter()),
        }
    }

    fn first(&self) -> Option<OrientedUnitig> {
        self.iter().next()
    }

    fn into_vec(self) -> Vec<OrientedUnitig> {
        match self {
            Self::Wide(path) => path,
            Self::Narrow(words) => {
                let mut path = Vec::with_capacity(words.len());
                for word in words {
                    path.push(Self::decode(word));
                }
                path
            }
        }
    }

    fn reverse_complement(mut self) -> Self {
        match &mut self {
            Self::Narrow(path) => {
                path.reverse();
                for word in path {
                    *word ^= 1;
                }
            }
            Self::Wide(path) => {
                path.reverse();
                for unitig in path {
                    *unitig = unitig.reverse();
                }
            }
        }
        self
    }

    fn canonical(self) -> Self {
        if self
            .iter()
            .rev()
            .map(OrientedUnitig::reverse)
            .cmp(self.iter())
            .is_lt()
        {
            self.reverse_complement()
        } else {
            self
        }
    }

    fn span(&self, graph: &UnitigGraph, k: usize) -> usize {
        let Some(first) = self.first() else {
            return 0;
        };
        graph.store.unitigs[first.id].len
            + self
                .iter()
                .skip(1)
                .map(|unitig| graph.store.unitigs[unitig.id].len.saturating_sub(k))
                .sum::<usize>()
    }

    fn contains_path(&self, needle: &[OrientedUnitig]) -> bool {
        if needle.is_empty() || needle.len() > self.len() {
            return false;
        }
        let matches = |query: &[OrientedUnitig]| {
            (0..=self.len() - query.len()).any(|start| {
                self.iter()
                    .skip(start)
                    .take(query.len())
                    .eq(query.iter().copied())
            })
        };
        if matches(needle) {
            return true;
        }
        let reverse = needle
            .iter()
            .rev()
            .map(|unitig| unitig.reverse())
            .collect::<Vec<_>>();
        matches(&reverse)
    }

    #[cfg(test)]
    fn ends_with(&self, needle: &[OrientedUnitig]) -> bool {
        self.len() >= needle.len()
            && self
                .iter()
                .rev()
                .take(needle.len())
                .eq(needle.iter().rev().copied())
    }

    #[cfg(test)]
    fn retained_heap_bytes(&self) -> usize {
        match self {
            Self::Narrow(path) => path.capacity() * std::mem::size_of::<u32>(),
            Self::Wide(path) => path.capacity() * std::mem::size_of::<OrientedUnitig>(),
        }
    }
}

impl fmt::Debug for CandidatePath {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        formatter.debug_list().entries(self.iter()).finish()
    }
}

impl PartialEq for CandidatePath {
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len() && self.iter().eq(other.iter())
    }
}

impl Eq for CandidatePath {}

impl PartialOrd for CandidatePath {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for CandidatePath {
    fn cmp(&self, other: &Self) -> Ordering {
        self.iter().cmp(other.iter())
    }
}

impl Hash for CandidatePath {
    fn hash<H: Hasher>(&self, state: &mut H) {
        // Hash the logical wide sequence, including its length, so narrow and
        // wide storage keep the original Vec<OrientedUnitig> hash stream.
        self.len().hash(state);
        for unitig in self.iter() {
            unitig.hash(state);
        }
    }
}

#[cfg(test)]
impl PartialEq<Vec<OrientedUnitig>> for CandidatePath {
    fn eq(&self, other: &Vec<OrientedUnitig>) -> bool {
        self.len() == other.len() && self.iter().eq(other.iter().copied())
    }
}

#[derive(Clone)]
enum CandidatePathIter<'a> {
    Narrow(std::slice::Iter<'a, u32>),
    Wide(std::slice::Iter<'a, OrientedUnitig>),
}

impl Iterator for CandidatePathIter<'_> {
    type Item = OrientedUnitig;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        match self {
            Self::Narrow(path) => path.next().map(|&word| CandidatePath::decode(word)),
            Self::Wide(path) => path.next().copied(),
        }
    }

    #[inline]
    fn nth(&mut self, index: usize) -> Option<Self::Item> {
        match self {
            Self::Narrow(path) => path.nth(index).map(|&word| CandidatePath::decode(word)),
            Self::Wide(path) => path.nth(index).copied(),
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let len = self.len();
        (len, Some(len))
    }
}

impl DoubleEndedIterator for CandidatePathIter<'_> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        match self {
            Self::Narrow(path) => path.next_back().map(|&word| CandidatePath::decode(word)),
            Self::Wide(path) => path.next_back().copied(),
        }
    }

    #[inline]
    fn nth_back(&mut self, index: usize) -> Option<Self::Item> {
        match self {
            Self::Narrow(path) => path
                .nth_back(index)
                .map(|&word| CandidatePath::decode(word)),
            Self::Wide(path) => path.nth_back(index).copied(),
        }
    }
}

impl ExactSizeIterator for CandidatePathIter<'_> {
    fn len(&self) -> usize {
        match self {
            Self::Narrow(path) => path.len(),
            Self::Wide(path) => path.len(),
        }
    }
}

impl FusedIterator for CandidatePathIter<'_> {}

// Transition ranking reads a bounded short context. This private view avoids
// unpacking a complete retained candidate while leaving seed Vecs unchanged.
trait UnitigPathView {
    fn unitig_len(&self) -> usize;
    fn unitig_at(&self, index: usize) -> OrientedUnitig;
}

impl UnitigPathView for CandidatePath {
    fn unitig_len(&self) -> usize {
        self.len()
    }

    #[inline]
    fn unitig_at(&self, index: usize) -> OrientedUnitig {
        match self {
            Self::Narrow(path) => Self::decode(path[index]),
            Self::Wide(path) => path[index],
        }
    }
}

impl UnitigPathView for [OrientedUnitig] {
    fn unitig_len(&self) -> usize {
        self.len()
    }

    #[inline]
    fn unitig_at(&self, index: usize) -> OrientedUnitig {
        self[index]
    }
}

impl UnitigPathView for Vec<OrientedUnitig> {
    fn unitig_len(&self) -> usize {
        self.len()
    }

    #[inline]
    fn unitig_at(&self, index: usize) -> OrientedUnitig {
        self[index]
    }
}

impl<const N: usize> UnitigPathView for [OrientedUnitig; N] {
    fn unitig_len(&self) -> usize {
        N
    }

    #[inline]
    fn unitig_at(&self, index: usize) -> OrientedUnitig {
        self[index]
    }
}

fn build_evidence_candidates(
    classes: &[EvidenceClass],
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    options: InferOptions,
) -> Result<Vec<Candidate>> {
    if classes.is_empty() {
        return Ok(Vec::new());
    }
    let worker_count = options.threads.max(1).min(classes.len());
    if worker_count == 1 {
        return Ok(build_evidence_candidate_shard(
            classes,
            graph,
            phase_index,
            options,
        ));
    }
    let shard_len = classes.len().div_ceil(worker_count);
    std::thread::scope(|scope| -> Result<Vec<Candidate>> {
        let mut workers = Vec::with_capacity(worker_count);
        for shard in classes.chunks(shard_len) {
            workers.push(
                scope.spawn(move || {
                    build_evidence_candidate_shard(shard, graph, phase_index, options)
                }),
            );
        }
        let mut candidates = Vec::new();
        for worker in workers {
            let shard = worker
                .join()
                .map_err(|_| anyhow::anyhow!("v2 inference worker panicked"))?;
            candidates.extend(shard);
        }
        Ok(candidates)
    })
}

fn build_evidence_candidate_shard(
    classes: &[EvidenceClass],
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    options: InferOptions,
) -> Vec<Candidate> {
    let mut candidates = Vec::new();
    for class in classes {
        let paths = extend_path_variants(
            class.path.clone(),
            graph,
            phase_index,
            options.dominant_edge_min_support,
            options.dominant_edge_ratio,
            options.coverage_fallback_min,
            options.coverage_fallback_ratio,
            options.max_extension_unitigs,
            options.max_path_variants,
        );
        for path in paths {
            candidates.push(Candidate {
                path: path.into(),
                safe: false,
                evidence_supported: class.pair_support > 0
                    || class.long_support > 0
                    || class.read_support >= options.dominant_edge_min_support,
                confidence_base: evidence_score(
                    class.read_support,
                    class.pair_support,
                    class.long_support,
                ),
                read_support: class.read_support,
                pair_support: class.pair_support,
                long_support: class.long_support,
            });
        }
    }
    candidates
}

#[derive(Debug, Clone)]
struct BridgeState {
    path: Vec<OrientedUnitig>,
    internal_bases: usize,
    score: u64,
}

fn build_ambiguous_pair_candidates(
    evidence: &EvidenceHypergraph,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Vec<Candidate> {
    let mut links = evidence
        .ambiguous_pair_links
        .iter()
        .filter(|(_, count)| **count >= options.dominant_edge_min_support)
        .map(|(&anchors, &count)| (anchors, count))
        .collect::<Vec<_>>();
    links.sort_unstable_by_key(|entry| entry.0);
    let max_bridges = options.max_path_variants.max(1);
    let mut candidates = Vec::new();
    for ((start, target), pair_support) in links {
        for bridge in enumerate_supported_pair_bridges(
            start,
            target,
            graph,
            phase_index,
            k,
            options.ambiguous_pair_max_hops,
            options.ambiguous_pair_max_bases,
            max_bridges,
        ) {
            for path in extend_path_variants(
                bridge,
                graph,
                phase_index,
                options.dominant_edge_min_support,
                options.dominant_edge_ratio,
                options.coverage_fallback_min,
                options.coverage_fallback_ratio,
                options.max_extension_unitigs,
                options.max_path_variants,
            ) {
                // Ambiguous mate links are useful only as a stricter rescue layer.  They
                // have endpoint support but no uniquely observed internal route, so do
                // not let the broader discovery-path risk budget legitimize them.
                let transition = path_transition_evidence(
                    &path,
                    graph,
                    phase_index,
                    options.dominant_edge_min_support,
                    options.dominant_edge_ratio,
                );
                if transition.non_dominant > options.component_flow_max_non_dominant.min(3)
                    || transition.unsupported > options.component_flow_max_unsupported.min(2)
                {
                    continue;
                }
                candidates.push(Candidate {
                    path: path.into(),
                    safe: false,
                    evidence_supported: true,
                    confidence_base: evidence_score(0, pair_support, 0),
                    read_support: 0,
                    pair_support,
                    long_support: 0,
                });
            }
        }
    }
    candidates
}

fn enumerate_supported_pair_bridges(
    start: OrientedUnitig,
    target: OrientedUnitig,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    max_paths: usize,
) -> Vec<Vec<OrientedUnitig>> {
    if start == target {
        return vec![vec![start]];
    }
    let beam_width = max_paths.max(1).saturating_mul(8);
    let mut frontier = vec![BridgeState {
        path: vec![start],
        internal_bases: 0,
        score: 0,
    }];
    let mut finished = Vec::<BridgeState>::new();
    for _ in 0..max_hops {
        let mut next_frontier = Vec::new();
        for state in frontier {
            let current = *state.path.last().unwrap();
            for &next in graph.successors(current) {
                if state.path.contains(&next) {
                    continue;
                }
                let mut path = state.path.clone();
                path.push(next);
                let edge_support = phase_index.support(&[current, next]) as u64;
                let score = state.score.saturating_add(edge_support);
                if next == target {
                    finished.push(BridgeState {
                        path,
                        internal_bases: state.internal_bases,
                        score,
                    });
                    continue;
                }
                let internal_bases = state
                    .internal_bases
                    .saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
                if internal_bases <= max_bases {
                    next_frontier.push(BridgeState {
                        path,
                        internal_bases,
                        score,
                    });
                }
            }
        }
        if next_frontier.is_empty() {
            break;
        }
        next_frontier.sort_unstable_by(|left, right| {
            right
                .score
                .cmp(&left.score)
                .then_with(|| left.internal_bases.cmp(&right.internal_bases))
                .then_with(|| left.path.cmp(&right.path))
        });
        next_frontier.truncate(beam_width);
        frontier = next_frontier;
    }
    finished.sort_unstable_by(|left, right| {
        right
            .score
            .cmp(&left.score)
            .then_with(|| left.internal_bases.cmp(&right.internal_bases))
            .then_with(|| left.path.cmp(&right.path))
    });
    finished.dedup_by(|left, right| left.path == right.path);
    finished.truncate(max_paths.max(1));
    finished.into_iter().map(|state| state.path).collect()
}

fn build_coverage_flow_candidates(
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Vec<Candidate> {
    let components = physical_components(graph);
    let mut sources = HashMap::<usize, Vec<OrientedUnitig>>::new();
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let unitig = OrientedUnitig { id, forward };
            if graph.predecessors(unitig).is_empty() {
                sources.entry(components[id]).or_default().push(unitig);
            }
        }
    }
    let mut residual = graph
        .store
        .unitigs
        .iter()
        .map(|unitig| unitig.mean_coverage.max(0.0))
        .collect::<Vec<_>>();
    let mut component_ids = sources.keys().copied().collect::<Vec<_>>();
    component_ids.sort_unstable();
    let mut candidates = Vec::new();
    let per_component_limit = options.component_flow_max_paths.max(1).min(256);
    for component in component_ids {
        let mut component_sources = sources.remove(&component).unwrap_or_default();
        component_sources.sort_unstable();
        for _ in 0..per_component_limit {
            let Some(start) = component_sources.iter().copied().max_by(|left, right| {
                residual[left.id]
                    .total_cmp(&residual[right.id])
                    .then_with(|| right.cmp(left))
            }) else {
                break;
            };
            if residual[start.id] < options.component_flow_min_coverage {
                break;
            }
            let mut path = vec![start];
            while path.len() < options.max_extension_unitigs {
                let current = *path.last().unwrap();
                let mut choices = graph
                    .successors(current)
                    .iter()
                    .copied()
                    .filter(|next| {
                        residual[next.id] >= options.component_flow_min_coverage
                            && !path.contains(next)
                    })
                    .collect::<Vec<_>>();
                if choices.is_empty() {
                    break;
                }
                choices.sort_unstable_by(|left, right| {
                    residual[right.id]
                        .total_cmp(&residual[left.id])
                        .then_with(|| {
                            phase_support_for_extension(&path, *right, phase_index)
                                .cmp(&phase_support_for_extension(&path, *left, phase_index))
                        })
                        .then_with(|| left.cmp(right))
                });
                path.push(choices[0]);
            }
            let flow = path
                .iter()
                .map(|unitig| residual[unitig.id])
                .fold(f32::INFINITY, f32::min);
            if !flow.is_finite() || flow < options.component_flow_min_coverage {
                residual[start.id] = 0.0;
                continue;
            }
            let mut seen = HashSet::new();
            for unitig in &path {
                if seen.insert(unitig.id) {
                    residual[unitig.id] = (residual[unitig.id] - flow).max(0.0);
                }
            }
            if candidate_span(&path, graph, k) < options.min_len {
                continue;
            }
            let read_support = flow.floor().min(u32::MAX as f32) as u32;
            candidates.push(Candidate {
                path: path.into(),
                safe: false,
                evidence_supported: read_support >= options.dominant_edge_min_support,
                confidence_base: evidence_score(read_support, 0, 0),
                read_support,
                pair_support: 0,
                long_support: 0,
            });
        }
    }
    candidates
}

fn phase_support_for_extension(
    path: &[OrientedUnitig],
    next: OrientedUnitig,
    phase_index: &PhaseIndex,
) -> u32 {
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let support = phase_index.right_support(&path[path.len() - context_len..], next);
        if support > 0 {
            return support;
        }
    }
    0
}

#[derive(Debug, Clone, Copy)]
struct FlowCandidateScore {
    objective: f64,
    span: usize,
    support: u64,
    risk: usize,
}

fn select_component_flow_candidates(
    candidates: Vec<Candidate>,
    _baseline: &[Candidate],
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Result<Vec<Candidate>> {
    let candidates = deduplicate_path_candidates(candidates);
    if candidates.is_empty() {
        return Ok(candidates);
    }
    let components = physical_components(graph);
    let mut groups = HashMap::<usize, Vec<(Candidate, FlowCandidateScore)>>::new();
    for candidate in candidates {
        let Some(first) = candidate.path.first() else {
            continue;
        };
        let transition = path_transition_evidence(
            &candidate.path,
            graph,
            phase_index,
            options.dominant_edge_min_support,
            options.dominant_edge_ratio,
        );
        if transition.non_dominant > options.component_flow_max_non_dominant
            || transition.unsupported > options.component_flow_max_unsupported
        {
            continue;
        }
        let span = candidate.path.span(graph, k);
        if span < options.min_len {
            continue;
        }
        let support = candidate.read_support as u64
            + 2 * candidate.pair_support as u64
            + 4 * candidate.long_support as u64;
        let bottleneck = candidate
            .path
            .iter()
            .map(|unitig| graph.store.unitigs[unitig.id].mean_coverage)
            .fold(f32::INFINITY, f32::min);
        if !bottleneck.is_finite() || bottleneck < options.component_flow_min_coverage {
            continue;
        }
        let bottleneck = bottleneck.max(0.0) as f64;
        let risk = transition.unsupported.saturating_mul(4) + transition.non_dominant;
        let objective = span as f64 * bottleneck.sqrt() * (1.0 + (1.0 + support as f64).ln())
            / (1.0 + risk as f64);
        groups.entry(components[first.id]).or_default().push((
            candidate,
            FlowCandidateScore {
                objective,
                span,
                support,
                risk,
            },
        ));
    }

    let mut component_ids = groups.keys().copied().collect::<Vec<_>>();
    component_ids.sort_unstable();
    let mut selected = Vec::new();
    for component in component_ids {
        let mut group = groups.remove(&component).unwrap_or_default();
        group.sort_unstable_by(|left, right| {
            right
                .1
                .objective
                .total_cmp(&left.1.objective)
                .then_with(|| left.1.risk.cmp(&right.1.risk))
                .then_with(|| right.1.support.cmp(&left.1.support))
                .then_with(|| right.1.span.cmp(&left.1.span))
                .then_with(|| left.0.path.cmp(&right.0.path))
        });
        // Rejected paths never consumed the component budget. The unique
        // path tie-breaker keeps the ranking of eligible paths unchanged.
        let budget = options.component_flow_max_paths.max(1);
        selected.extend(
            group
                .into_iter()
                .take(budget)
                .map(|(candidate, _)| candidate),
        );
    }
    Ok(selected)
}

fn select_component_flow_alternatives(
    mut baseline: Vec<Candidate>,
    expanded: Vec<Candidate>,
    evidence: &EvidenceHypergraph,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Result<Vec<Candidate>> {
    let baseline_paths = baseline
        .iter()
        .map(|candidate| &candidate.path)
        .collect::<HashSet<_>>();
    let alternatives = deduplicate_path_candidates(expanded)
        .into_iter()
        .filter(|candidate| !baseline_paths.contains(&candidate.path))
        .collect::<Vec<_>>();
    drop(baseline_paths);
    let alternatives =
        select_component_flow_candidates(alternatives, &baseline, graph, phase_index, k, options)?;
    if options.joint_path_cover {
        let components = physical_components(graph);
        let selected = select_joint_path_cover_alternatives(
            &baseline,
            alternatives,
            evidence,
            &components,
            options.joint_path_cover_min_unique_support,
            options.component_flow_max_paths,
        );
        baseline.extend(selected);
    } else {
        baseline.extend(alternatives);
    }
    Ok(baseline)
}

fn select_joint_path_cover_alternatives(
    baseline: &[Candidate],
    alternatives: Vec<Candidate>,
    evidence: &EvidenceHypergraph,
    components: &[usize],
    min_unique_support: u32,
    max_paths_per_component: usize,
) -> Vec<Candidate> {
    if alternatives.is_empty() {
        return alternatives;
    }
    let baseline_postings = path_postings(baseline, components.len());
    let alternative_postings = path_postings(&alternatives, components.len());
    let mut class_alternatives = Vec::<Vec<usize>>::new();
    let mut class_weights = Vec::<u64>::new();
    let mut candidate_classes = vec![Vec::<usize>::new(); alternatives.len()];
    let mut gains = vec![0_u64; alternatives.len()];
    for class in evidence
        .classes
        .iter()
        .filter(|class| class.path.len() >= 2)
    {
        if !compatible_paths(&class.path, baseline, &baseline_postings).is_empty() {
            continue;
        }
        let compatible = compatible_paths(&class.path, &alternatives, &alternative_postings);
        if compatible.is_empty() {
            continue;
        }
        let class_index = class_weights.len();
        let weight = class.total_support() as u64;
        class_weights.push(weight);
        for &candidate in &compatible {
            gains[candidate] = gains[candidate].saturating_add(weight);
            candidate_classes[candidate].push(class_index);
        }
        class_alternatives.push(compatible);
    }

    let minimum = min_unique_support.max(1) as u64;
    let mut pending = BinaryHeap::<(u64, Reverse<usize>)>::new();
    for (candidate, &gain) in gains.iter().enumerate() {
        if gain >= minimum {
            pending.push((gain, Reverse(candidate)));
        }
    }
    let mut selected_per_component = HashMap::<usize, usize>::new();
    let mut selected = vec![false; alternatives.len()];
    let mut covered = vec![false; class_weights.len()];
    let mut selected_order = Vec::new();
    while let Some((queued_gain, Reverse(candidate))) = pending.pop() {
        if selected[candidate] || queued_gain != gains[candidate] || queued_gain < minimum {
            continue;
        }
        let Some(first) = alternatives[candidate].path.first() else {
            continue;
        };
        let component = components[first.id];
        let component_count = selected_per_component.entry(component).or_default();
        if *component_count >= max_paths_per_component.max(1) {
            continue;
        }
        selected[candidate] = true;
        *component_count += 1;
        selected_order.push(candidate);
        for &class in &candidate_classes[candidate] {
            if std::mem::replace(&mut covered[class], true) {
                continue;
            }
            let weight = class_weights[class];
            for &other in &class_alternatives[class] {
                if selected[other] {
                    continue;
                }
                gains[other] = gains[other].saturating_sub(weight);
                if gains[other] >= minimum {
                    pending.push((gains[other], Reverse(other)));
                }
            }
        }
    }
    selected_order
        .into_iter()
        .map(|index| alternatives[index].clone())
        .collect()
}

fn path_postings(candidates: &[Candidate], unitigs: usize) -> Vec<Vec<usize>> {
    let mut postings = vec![Vec::<usize>::new(); unitigs];
    for (candidate, value) in candidates.iter().enumerate() {
        let mut ids = value
            .path
            .iter()
            .map(|unitig| unitig.id)
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            if let Some(posting) = postings.get_mut(id) {
                posting.push(candidate);
            }
        }
    }
    postings
}

fn compatible_paths(
    evidence_path: &[OrientedUnitig],
    candidates: &[Candidate],
    postings: &[Vec<usize>],
) -> Vec<usize> {
    let Some(indices) = evidence_path
        .iter()
        .filter_map(|unitig| postings.get(unitig.id))
        .min_by_key(|indices| indices.len())
    else {
        return Vec::new();
    };
    indices
        .iter()
        .copied()
        .filter(|&index| candidates[index].path.contains_path(evidence_path))
        .collect()
}

fn candidate_span(path: &[OrientedUnitig], graph: &UnitigGraph, k: usize) -> usize {
    let Some(first) = path.first() else {
        return 0;
    };
    graph.store.unitigs[first.id].len
        + path
            .iter()
            .skip(1)
            .map(|unitig| graph.store.unitigs[unitig.id].len.saturating_sub(k))
            .sum::<usize>()
}

fn physical_components(graph: &UnitigGraph) -> Vec<usize> {
    let mut sets = DisjointSets::new(graph.store.len());
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let from = OrientedUnitig { id, forward };
            for next in graph.successors(from) {
                sets.union(id, next.id);
            }
        }
    }
    let mut roots = Vec::with_capacity(graph.store.len());
    let mut labels = HashMap::<usize, usize>::new();
    for id in 0..graph.store.len() {
        let root = sets.find(id);
        let next_label = labels.len();
        roots.push(*labels.entry(root).or_insert(next_label));
    }
    roots
}

struct DisjointSets {
    parent: Vec<usize>,
    rank: Vec<u8>,
}

impl DisjointSets {
    fn new(size: usize) -> Self {
        Self {
            parent: (0..size).collect(),
            rank: vec![0; size],
        }
    }

    fn find(&mut self, value: usize) -> usize {
        if self.parent[value] != value {
            self.parent[value] = self.find(self.parent[value]);
        }
        self.parent[value]
    }

    fn union(&mut self, left: usize, right: usize) {
        let mut left = self.find(left);
        let mut right = self.find(right);
        if left == right {
            return;
        }
        if self.rank[left] < self.rank[right] {
            std::mem::swap(&mut left, &mut right);
        }
        self.parent[right] = left;
        if self.rank[left] == self.rank[right] {
            self.rank[left] = self.rank[left].saturating_add(1);
        }
    }
}

fn deduplicate_path_candidates(mut candidates: Vec<Candidate>) -> Vec<Candidate> {
    for candidate in &mut candidates {
        candidate.path = std::mem::take(&mut candidate.path).canonical();
    }
    candidates.sort_unstable_by(|left, right| left.path.cmp(&right.path));
    candidates.dedup_by(|candidate, existing| {
        if existing.path != candidate.path {
            return false;
        }
        existing.safe |= candidate.safe;
        existing.evidence_supported |= candidate.evidence_supported;
        existing.confidence_base = existing.confidence_base.max(candidate.confidence_base);
        existing.read_support = existing.read_support.saturating_add(candidate.read_support);
        existing.pair_support = existing.pair_support.saturating_add(candidate.pair_support);
        existing.long_support = existing.long_support.saturating_add(candidate.long_support);
        true
    });
    candidates.shrink_to_fit();
    candidates
}

fn safe_paths(graph: &UnitigGraph) -> Vec<Vec<OrientedUnitig>> {
    let mut paths = Vec::new();
    let mut used_ids = vec![false; graph.store.len()];
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let start = OrientedUnitig { id, forward };
            if used_ids[id] || graph.predecessors(start).len() == 1 {
                continue;
            }
            let mut path = vec![start];
            used_ids[start.id] = true;
            let mut current = start;
            while graph.successors(current).len() == 1 {
                let next = graph.successors(current)[0];
                if graph.predecessors(next).len() != 1 || path.contains(&next) {
                    break;
                }
                path.push(next);
                used_ids[next.id] = true;
                current = next;
            }
            paths.push(canonical_path(path));
        }
    }
    for id in 0..graph.store.len() {
        if !used_ids[id] {
            paths.push(vec![OrientedUnitig { id, forward: true }]);
        }
    }
    paths.sort();
    paths.dedup();
    paths
}

fn extend_path(
    path: &mut Vec<OrientedUnitig>,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
    coverage_min: f32,
    coverage_ratio: f64,
    max_unitigs: usize,
) {
    while path.len() < max_unitigs {
        let current = *path.last().unwrap();
        let choices = graph.successors(current);
        let next = if choices.len() == 1 {
            Some(choices[0])
        } else {
            choose_phased_right(path, choices, phase_index, min_support, min_ratio)
                .or_else(|| choose_coverage_dominant(choices, graph, coverage_min, coverage_ratio))
        };
        let Some(next) = next else {
            break;
        };
        if path.contains(&next) {
            break;
        }
        path.push(next);
    }
    while path.len() < max_unitigs {
        let current = path[0];
        let incoming = graph.predecessors(current);
        let previous = if incoming.len() == 1 {
            Some(incoming[0])
        } else {
            choose_phased_left(path, incoming, phase_index, min_support, min_ratio)
                .or_else(|| choose_coverage_dominant(incoming, graph, coverage_min, coverage_ratio))
        };
        let Some(previous) = previous else {
            break;
        };
        if path.contains(&previous) {
            break;
        }
        path.insert(0, previous);
    }
}

#[derive(Debug, Clone)]
struct ScoredPath {
    path: Vec<OrientedUnitig>,
    score: u64,
}

// A failed experimental nomination must not consume an original seed slot.
// Both views borrow the same immutable witness index; the original walk is
// derived from this seed and graph rather than any saved transcript sequence.
#[allow(clippy::too_many_arguments)]
fn extend_path_variants(
    seed: Vec<OrientedUnitig>,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
    coverage_min: f32,
    coverage_ratio: f64,
    max_unitigs: usize,
    max_variants: usize,
) -> Vec<Vec<OrientedUnitig>> {
    let walk = |seed, phase| {
        extend_path_variants_unchecked(
            seed,
            graph,
            phase,
            min_support,
            min_ratio,
            coverage_min,
            coverage_ratio,
            max_unitigs,
            max_variants,
        )
    };
    let Some(origins) = phase_index.origins.as_ref().filter(|_| max_variants > 1) else {
        return walk(seed, phase_index);
    };
    let original_phase = phase_index.without_origins();
    let original = walk(seed.clone(), &original_phase);
    let proposed = walk(seed, phase_index);
    preserve_original_seed_slots(
        original,
        proposed,
        graph,
        &original_phase,
        origins,
        min_support,
        min_ratio,
        max_variants,
    )
}

#[allow(clippy::too_many_arguments)]
fn preserve_original_seed_slots(
    original: Vec<Vec<OrientedUnitig>>,
    proposed: Vec<Vec<OrientedUnitig>>,
    graph: &UnitigGraph,
    original_phase: &PhaseIndex,
    origins: &PhaseOriginIndex,
    min_support: u32,
    min_ratio: f64,
    max_variants: usize,
) -> Vec<Vec<OrientedUnitig>> {
    let additions = proposed
        .into_iter()
        .filter(|path| {
            !original.contains(path)
                && path_transition_evidence(path, graph, original_phase, min_support, min_ratio)
                    .unsupported
                    == 0
                && origins.whole_candidate_supported(path, min_support)
        })
        .collect::<Vec<_>>();
    if additions.is_empty() {
        return original;
    }
    let mut choices = original
        .into_iter()
        .enumerate()
        .map(|(rank, path)| ScoredPath {
            path,
            score: u64::MAX - rank as u64,
        })
        .collect::<Vec<_>>();
    choices.extend(
        additions
            .into_iter()
            .map(|path| ScoredPath { path, score: 0 }),
    );
    preserve_phase_variants(&mut choices, origins, min_support, max_variants);
    choices.into_iter().map(|value| value.path).collect()
}

fn extend_path_variants_unchecked(
    seed: Vec<OrientedUnitig>,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
    coverage_min: f32,
    coverage_ratio: f64,
    max_unitigs: usize,
    max_variants: usize,
) -> Vec<Vec<OrientedUnitig>> {
    if max_variants <= 1 {
        let mut path = seed;
        extend_path(
            &mut path,
            graph,
            phase_index,
            min_support,
            min_ratio,
            coverage_min,
            coverage_ratio,
            max_unitigs,
        );
        return vec![path];
    }
    let right = extend_right_variants(
        ScoredPath {
            path: seed,
            score: 0,
        },
        graph,
        phase_index,
        min_support,
        min_ratio,
        coverage_min,
        coverage_ratio,
        max_unitigs,
        max_variants,
    );
    let mut both = Vec::new();
    for path in right {
        both.extend(extend_left_variants(
            path,
            graph,
            phase_index,
            min_support,
            min_ratio,
            coverage_min,
            coverage_ratio,
            max_unitigs,
            max_variants,
        ));
        both.sort_unstable_by(|left, right| {
            right
                .score
                .cmp(&left.score)
                .then_with(|| left.path.cmp(&right.path))
        });
        both.dedup_by(|left, right| left.path == right.path);
        if let Some(origins) = &phase_index.origins {
            preserve_phase_variants(&mut both, origins, min_support, max_variants);
        } else {
            both.truncate(max_variants);
        }
    }
    both.into_iter().map(|value| value.path).collect()
}

fn preserve_phase_variants(
    candidates: &mut Vec<ScoredPath>,
    origins: &PhaseOriginIndex,
    floor: u32,
    cap: usize,
) {
    if candidates.len() <= cap {
        return;
    }
    let matches = candidates
        .iter()
        .map(|candidate| {
            origins
                .matched_origins(&candidate.path)
                .map(|(matched, _)| matched)
                .unwrap_or_else(|_| origins.empty_matches())
        })
        .collect::<Vec<_>>();
    let keys = matches
        .iter()
        .map(|matched| {
            matched
                .iter()
                .filter(|value| value.support >= floor)
                .map(|value| value.key)
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut selected = vec![0usize];
    let mut covered = keys[0].iter().copied().collect::<HashSet<_>>();
    while selected.len() < cap {
        let next = (0..candidates.len())
            .filter(|index| !selected.contains(index))
            .max_by(|&a, &b| {
                let gain = |index: usize| {
                    let sources = matches[index]
                        .iter()
                        .filter(|value| value.support >= floor && !covered.contains(&value.key))
                        .flat_map(|value| value.sources.iter().copied())
                        .collect::<HashSet<_>>();
                    sources
                        .into_iter()
                        .map(|source| origins.weights[source] as u64)
                        .sum::<u64>()
                };
                gain(a).cmp(&gain(b)).then_with(|| b.cmp(&a))
            })
            .unwrap();
        selected.push(next);
        covered.extend(keys[next].iter().copied());
    }
    selected.sort_unstable();
    let mut old = std::mem::take(candidates)
        .into_iter()
        .map(Some)
        .collect::<Vec<_>>();
    *candidates = selected
        .into_iter()
        .map(|index| old[index].take().unwrap())
        .collect();
}

fn choose_coverage_dominant(
    choices: &[OrientedUnitig],
    graph: &UnitigGraph,
    min_coverage: f32,
    min_ratio: f64,
) -> Option<OrientedUnitig> {
    if min_coverage <= 0.0 || choices.is_empty() {
        return None;
    }
    let mut ranked = choices
        .iter()
        .map(|&unitig| (unitig, graph.store.unitigs[unitig.id].mean_coverage))
        .collect::<Vec<_>>();
    ranked.sort_unstable_by(|left, right| {
        right
            .1
            .total_cmp(&left.1)
            .then_with(|| left.0.cmp(&right.0))
    });
    let (best, best_coverage) = ranked[0];
    let runner_up = ranked.get(1).map(|value| value.1).unwrap_or(0.0);
    if best_coverage < min_coverage {
        return None;
    }
    if runner_up > 0.0 && best_coverage as f64 / (runner_up as f64) < min_ratio {
        return None;
    }
    Some(best)
}

fn extend_right_variants(
    seed: ScoredPath,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    dominance_ratio: f64,
    coverage_min: f32,
    coverage_ratio: f64,
    max_unitigs: usize,
    max_variants: usize,
) -> Vec<ScoredPath> {
    let mut pending = vec![seed];
    let mut finished = Vec::new();
    while let Some(mut candidate) = pending.pop() {
        loop {
            if candidate.path.len() >= max_unitigs {
                break;
            }
            let current = *candidate.path.last().unwrap();
            let choices = graph.successors(current);
            if let [only] = *choices {
                if candidate.path.contains(&only) {
                    break;
                }
                candidate.path.push(only);
                continue;
            }
            let mut ranked = supported_right_choices(
                &candidate.path,
                choices,
                phase_index,
                min_support,
                dominance_ratio,
            );
            if ranked.is_empty() {
                ranked.extend(
                    choose_coverage_dominant(choices, graph, coverage_min, coverage_ratio)
                        .map(|next| (next, 0)),
                );
            }
            let usable = ranked
                .into_iter()
                .filter(|(next, _)| !candidate.path.contains(next))
                .collect::<Vec<_>>();
            let Some(&(best, support)) = usable.first() else {
                break;
            };
            let remaining = max_variants.saturating_sub(pending.len() + finished.len() + 1);
            for &(alternative, alternative_support) in usable.iter().skip(1).take(remaining) {
                let mut branched = candidate.clone();
                branched.path.push(alternative);
                branched.score = branched.score.saturating_add(alternative_support as u64);
                pending.push(branched);
            }
            candidate.path.push(best);
            candidate.score = candidate.score.saturating_add(support as u64);
        }
        finished.push(candidate);
        if finished.len() >= max_variants {
            break;
        }
    }
    finished
}

fn extend_left_variants(
    seed: ScoredPath,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    dominance_ratio: f64,
    coverage_min: f32,
    coverage_ratio: f64,
    max_unitigs: usize,
    max_variants: usize,
) -> Vec<ScoredPath> {
    let mut pending = vec![seed];
    let mut finished = Vec::new();
    while let Some(mut candidate) = pending.pop() {
        loop {
            if candidate.path.len() >= max_unitigs {
                break;
            }
            let current = candidate.path[0];
            let choices = graph.predecessors(current);
            if let [only] = *choices {
                if candidate.path.contains(&only) {
                    break;
                }
                candidate.path.insert(0, only);
                continue;
            }
            let mut ranked = supported_left_choices(
                &candidate.path,
                choices,
                phase_index,
                min_support,
                dominance_ratio,
            );
            if ranked.is_empty() {
                ranked.extend(
                    choose_coverage_dominant(choices, graph, coverage_min, coverage_ratio)
                        .map(|previous| (previous, 0)),
                );
            }
            let usable = ranked
                .into_iter()
                .filter(|(previous, _)| !candidate.path.contains(previous))
                .collect::<Vec<_>>();
            let Some(&(best, support)) = usable.first() else {
                break;
            };
            let remaining = max_variants.saturating_sub(pending.len() + finished.len() + 1);
            for &(alternative, alternative_support) in usable.iter().skip(1).take(remaining) {
                let mut branched = candidate.clone();
                branched.path.insert(0, alternative);
                branched.score = branched.score.saturating_add(alternative_support as u64);
                pending.push(branched);
            }
            candidate.path.insert(0, best);
            candidate.score = candidate.score.saturating_add(support as u64);
        }
        finished.push(candidate);
        if finished.len() >= max_variants {
            break;
        }
    }
    finished
}

fn supported_right_choices(
    path: &[OrientedUnitig],
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
    min_support: u32,
    dominance_ratio: f64,
) -> Vec<(OrientedUnitig, u32)> {
    let preserve = |ranked| match &phase_index.origins {
        Some(origins) => {
            origins.augment_choices(ranked, path, choices, min_support, dominance_ratio)
        }
        None => ranked,
    };
    let mut whole_path = phase_index.whole_path_right_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        retain_unresolved_alternatives(&mut whole_path, dominance_ratio);
        return preserve(whole_path);
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[path.len() - context_len..];
        let mut ranked = choices
            .iter()
            .map(|&next| (next, phase_index.right_support(context, next)))
            .filter(|value| value.1 >= min_support)
            .collect::<Vec<_>>();
        if !ranked.is_empty() {
            ranked.sort_unstable_by(|left, right| {
                right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
            });
            retain_unresolved_alternatives(&mut ranked, dominance_ratio);
            return preserve(ranked);
        }
    }
    preserve(Vec::new())
}

fn supported_left_choices(
    path: &[OrientedUnitig],
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
    min_support: u32,
    dominance_ratio: f64,
) -> Vec<(OrientedUnitig, u32)> {
    let preserve = |ranked: Vec<(OrientedUnitig, u32)>| match &phase_index.origins {
        Some(origins) => {
            let reversed = reverse_path(path);
            let choices = choices
                .iter()
                .map(|unitig| unitig.reverse())
                .collect::<Vec<_>>();
            let ranked = ranked
                .into_iter()
                .map(|(unitig, support)| (unitig.reverse(), support))
                .collect();
            origins
                .augment_choices(ranked, &reversed, &choices, min_support, dominance_ratio)
                .into_iter()
                .map(|(unitig, support)| (unitig.reverse(), support))
                .collect()
        }
        None => ranked,
    };
    let mut whole_path = phase_index.whole_path_left_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        retain_unresolved_alternatives(&mut whole_path, dominance_ratio);
        return preserve(whole_path);
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[..context_len];
        let mut ranked = choices
            .iter()
            .map(|&previous| (previous, phase_index.left_support(previous, context)))
            .filter(|value| value.1 >= min_support)
            .collect::<Vec<_>>();
        if !ranked.is_empty() {
            ranked.sort_unstable_by(|left, right| {
                right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
            });
            retain_unresolved_alternatives(&mut ranked, dominance_ratio);
            return preserve(ranked);
        }
    }
    preserve(Vec::new())
}

fn retain_unresolved_alternatives(ranked: &mut Vec<(OrientedUnitig, u32)>, dominance_ratio: f64) {
    let Some(best_support) = ranked.first().map(|value| value.1) else {
        return;
    };
    ranked.retain(|value| {
        value.1 == best_support
            || (value.1 > 0 && best_support as f64 / (value.1 as f64) < dominance_ratio)
    });
}

fn choose_phased_right(
    path: &[OrientedUnitig],
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
) -> Option<OrientedUnitig> {
    let whole_path = phase_index.whole_path_right_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        return choose_ranked(whole_path, min_support, min_ratio);
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[path.len() - context_len..];
        let ranked: Vec<_> = choices
            .iter()
            .map(|&next| (next, phase_index.right_support(context, next)))
            .collect();
        if ranked.iter().any(|value| value.1 >= min_support) {
            return choose_ranked(ranked, min_support, min_ratio);
        }
    }
    None
}

fn choose_phased_left(
    path: &[OrientedUnitig],
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
) -> Option<OrientedUnitig> {
    let whole_path = phase_index.whole_path_left_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        return choose_ranked(whole_path, min_support, min_ratio);
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[..context_len];
        let ranked: Vec<_> = choices
            .iter()
            .map(|&previous| (previous, phase_index.left_support(previous, context)))
            .collect();
        if ranked.iter().any(|value| value.1 >= min_support) {
            return choose_ranked(ranked, min_support, min_ratio);
        }
    }
    None
}

// Each key retains either a merge-to-fork choice footprint or consecutive
// informative chosen edges, including their full intervening context.
// Different read starts and storage-prefix lengths do not change its identity.
struct PhaseOriginIndex {
    keys: HashMap<Arc<[OrientedUnitig]>, usize>,
    key_paths: Vec<Arc<[OrientedUnitig]>>,
    horizons: Vec<(usize, usize)>,
    summary_refs: Arc<AtomicUsize>,
    source_paths: HashMap<usize, Box<[OrientedUnitig]>>,
    cache: Mutex<PhaseOriginCache>,
    sources: Vec<Vec<usize>>,
    source_placements: Vec<Vec<Arc<[PhaseSourcePlacement]>>>,
    anchor_inspections: usize,
    support: Vec<u32>,
    weights: Vec<u32>,
    pair_counts: Vec<u32>,
    long_counts: Vec<u32>,
    degrees: Vec<(usize, usize)>,
    positive_advance: Vec<bool>,
    advances: Vec<usize>,
    k: usize,
    max_pair_fragment_bases: usize,
}

#[derive(Default)]
struct PhaseOriginCache {
    whole_paths: HashMap<(usize, u32), bool>,
    token_leaves: HashMap<OrientedUnitig, usize>,
    token_branches: HashMap<(usize, usize), usize>,
    token_nodes: usize,
    contexts: HashMap<PhaseOriginProjection, Arc<PhaseCompatibleSources>>,
    source_sets: HashMap<Arc<[usize]>, Arc<PhaseCompatibleSources>>,
    source_clips: HashMap<PhaseSourceClip, usize>,
    source_clip_hits: usize,
    root_equalities: usize,
    source_queries: usize,
    overlap_inspections: usize,
    summary_ref_peak: usize,
    memo_references: usize,
    path_tokens: usize,
    associations: usize,
    inspections: usize,
    failed: Option<&'static str>,
}

struct PhaseOriginMatch {
    key: usize,
    sources: Arc<[usize]>,
    support: u32,
}

#[derive(Hash, Eq, PartialEq)]
struct PhaseOriginProjection {
    key: usize,
    origin_start: usize,
    context: usize,
}

#[derive(Clone, Copy, Hash, Eq, PartialEq, Debug)]
struct PhaseSourcePlacement {
    reverse: bool,
    start: usize,
}
#[derive(Clone, Copy, Hash, Eq, PartialEq)]
struct PhaseSourceClip {
    source: usize,
    reverse: bool,
    source_start: usize,
    length: usize,
}

struct PhaseCompatibleSources {
    sources: Arc<[usize]>,
    support: u32,
}

// Summaries belong to the small active nomination group. Their Class sets
// remain shared, but redundant full candidate paths are never cached globally.
struct PhaseOriginMatches {
    entries: Box<[PhaseOriginMatch]>,
    live_refs: Arc<AtomicUsize>,
}
impl std::ops::Deref for PhaseOriginMatches {
    type Target = [PhaseOriginMatch];
    fn deref(&self) -> &Self::Target {
        &self.entries
    }
}
impl Drop for PhaseOriginMatches {
    fn drop(&mut self) {
        self.live_refs
            .fetch_sub(self.entries.len(), AtomicOrdering::Relaxed);
    }
}

enum PhaseSourceUnion {
    Shared(Arc<PhaseCompatibleSources>),
    Sorted(Vec<usize>),
}
fn collect_phase_source_union(
    matches: impl IntoIterator<Item = Result<Arc<PhaseCompatibleSources>>>,
) -> Result<PhaseSourceUnion> {
    let mut first = None::<Arc<PhaseCompatibleSources>>;
    let mut unique = None::<HashSet<usize>>;
    for matched in matches {
        let matched = matched?;
        if let Some(initial) = &first {
            // The common repeated-occurrence case needs neither a second Arc
            // list nor occurrence-times-Class scratch allocation.
            if Arc::ptr_eq(initial, &matched) {
                continue;
            }
            let sources = unique.get_or_insert_with(|| initial.sources.iter().copied().collect());
            sources.extend(matched.sources.iter().copied());
        } else {
            first = Some(matched);
        }
    }
    if let Some(unique) = unique {
        let mut sources = unique.into_iter().collect::<Vec<_>>();
        sources.sort_unstable();
        Ok(PhaseSourceUnion::Sorted(sources))
    } else if let Some(first) = first {
        Ok(PhaseSourceUnion::Shared(first))
    } else {
        Ok(PhaseSourceUnion::Sorted(Vec::new()))
    }
}

// Source position arrays carry geometry only. Their Class/key membership
// stays in each ordered posting, even when an equal position array is shared.
fn phase_source_index_room(retained: usize, scratch: usize, added: usize) -> Result<()> {
    anyhow::ensure!(
        retained
            .checked_add(scratch)
            .and_then(|n| n.checked_add(added))
            .is_some_and(|n| n <= 32_000_000),
        "phase-origin cached path-key reference bound exceeded"
    );
    Ok(())
}

fn phase_source_key_scratch(retained: usize, keys: usize) -> Result<usize> {
    let scratch = keys
        .checked_mul(3)
        .ok_or_else(|| anyhow::anyhow!("phase-origin cached path-key reference bound exceeded"))?;
    phase_source_index_room(retained, scratch, 0)?;
    Ok(scratch)
}

fn intern_phase_source_placements(
    placements: Vec<PhaseSourcePlacement>,
    interned: &mut HashSet<Arc<[PhaseSourcePlacement]>>,
    retained: &mut usize,
    scratch: usize,
) -> Result<Arc<[PhaseSourcePlacement]>> {
    phase_source_index_room(*retained, scratch, 0)?;
    if let Some(existing) = interned.get(placements.as_slice()) {
        return Ok(Arc::clone(existing));
    }
    // Charge the physical position records and the temporary interner's Arc
    // before allocation. The old Class scratch vector is still charged here.
    let added = placements
        .len()
        .checked_add(1)
        .ok_or_else(|| anyhow::anyhow!("phase-origin cached path-key reference bound exceeded"))?;
    phase_source_index_room(*retained, scratch, added)?;
    let placements: Arc<[PhaseSourcePlacement]> = placements.into();
    *retained += added;
    interned.insert(Arc::clone(&placements));
    Ok(placements)
}

impl PhaseOriginIndex {
    fn build(
        graph: &UnitigGraph,
        evidence: &EvidenceHypergraph,
        k: usize,
        max_pair_fragment_bases: usize,
    ) -> Result<Self> {
        let degrees = (0..graph.store.len())
            .flat_map(|id| {
                [false, true].map(move |forward| {
                    let unitig = OrientedUnitig { id, forward };
                    (
                        graph.predecessors(unitig).len(),
                        graph.successors(unitig).len(),
                    )
                })
            })
            .collect();
        let positive_advance = graph
            .store
            .unitigs
            .iter()
            .map(|unitig| unitig.len > k)
            .collect();
        let valid_sources = evidence
            .classes
            .iter()
            .map(|class| valid_graph_phase_source(graph, &class.path))
            .collect::<Vec<_>>();
        let advances = graph
            .store
            .unitigs
            .iter()
            .map(|unitig| unitig.len.saturating_sub(k))
            .collect();
        Self::from_observations(
            degrees,
            evidence,
            positive_advance,
            &valid_sources,
            advances,
            k,
            max_pair_fragment_bases,
        )
    }

    fn from_observations(
        degrees: Vec<(usize, usize)>,
        evidence: &EvidenceHypergraph,
        positive_advance: Vec<bool>,
        valid_sources: &[bool],
        advances: Vec<usize>,
        k: usize,
        max_pair_fragment_bases: usize,
    ) -> Result<Self> {
        anyhow::ensure!(
            valid_sources.len() == evidence.classes.len()
                && degrees.len() == positive_advance.len() * 2
                && advances.len() == positive_advance.len()
                && max_pair_fragment_bases > 0,
            "invalid phase-origin source projection"
        );
        let mut result = Self {
            keys: HashMap::new(),
            key_paths: Vec::new(),
            horizons: Vec::new(),
            summary_refs: Arc::new(AtomicUsize::new(0)),
            source_paths: HashMap::new(),
            cache: Mutex::new(PhaseOriginCache::default()),
            sources: Vec::new(),
            source_placements: Vec::new(),
            anchor_inspections: 0,
            support: Vec::new(),
            weights: evidence
                .classes
                .iter()
                .map(EvidenceClass::total_support)
                .collect(),
            pair_counts: evidence
                .classes
                .iter()
                .map(|class| class.pair_support)
                .collect(),
            long_counts: evidence
                .classes
                .iter()
                .map(|class| class.long_support)
                .collect(),
            degrees,
            positive_advance,
            advances,
            k,
            max_pair_fragment_bases,
        };
        let mut postings = 0usize;
        let mut retained_tokens = 0usize;
        let mut source_refs = 0usize;
        let mut anchor_inspections = 0usize;
        let mut placement_sets = HashSet::<Arc<[PhaseSourcePlacement]>>::new();
        for (source, class) in evidence.classes.iter().enumerate() {
            if !valid_sources[source] || (class.pair_support == 0 && class.long_support == 0) {
                continue;
            }
            // Pair-backed Class token layout must fit even the necessary
            // minimum marker span. This is still not raw mate geometry proof.
            if result
                .minimum_marker_span(&class.path)
                .is_none_or(|span| span > max_pair_fragment_bases)
            {
                result.pair_counts[source] = 0;
                if class.long_support == 0 {
                    continue;
                }
            }
            let mut keys = std::collections::BTreeSet::new();
            for path in [class.path.clone(), reverse_path(&class.path)] {
                for key in result.observed_keys(&path) {
                    keys.insert(key);
                }
            }
            if !keys.is_empty() {
                retained_tokens += class.path.len();
                anyhow::ensure!(
                    retained_tokens <= 16_000_000,
                    "phase-origin retained context bound exceeded"
                );
                result
                    .source_paths
                    .insert(source, class.path.clone().into_boxed_slice());
            }
            // Only this Class's eligible keys participate. Group equal
            // lengths so a concrete source window is inspected once, rather
            // than rescanned for every key of that length. Dictionary equality
            // compares the complete token slice; hash values are not proof.
            // Reserve before allocating new Class scratch: key vector,
            // dictionary entries and placement rows. Generated positions are
            // charged separately until that scratch is consumed.
            let mut class_scratch = phase_source_key_scratch(source_refs, keys.len())?;
            let keys = keys.into_iter().collect::<Vec<_>>();
            let mut dictionaries =
                std::collections::BTreeMap::<usize, HashMap<&[OrientedUnitig], usize>>::new();
            for (position, key) in keys.iter().enumerate() {
                dictionaries
                    .entry(key.len())
                    .or_default()
                    .insert(key, position);
            }
            let mut all_placements = (0..keys.len()).map(|_| Vec::new()).collect::<Vec<_>>();
            for (reverse, path) in [
                (false, class.path.clone()),
                (true, reverse_path(&class.path)),
            ] {
                for (&length, dictionary) in &dictionaries {
                    for (start, window) in path.windows(length).enumerate() {
                        anchor_inspections = anchor_inspections
                            .checked_add(1)
                            .filter(|&n| n <= 500_000_000)
                            .ok_or_else(|| {
                                anyhow::anyhow!("phase-origin pool inspection bound exceeded")
                            })?;
                        if let Some(&position) = dictionary.get(window) {
                            phase_source_index_room(source_refs, class_scratch, 1)?;
                            class_scratch += 1;
                            all_placements[position].push(PhaseSourcePlacement { reverse, start });
                        }
                    }
                }
            }
            // Retain the former BTree key order and Class-ID posting order.
            for (key, placements) in keys.into_iter().zip(all_placements) {
                postings += 1;
                anyhow::ensure!(postings <= 9_000_000, "phase-origin posting bound exceeded");
                let id = if let Some(&id) = result.keys.get(key.as_slice()) {
                    id
                } else {
                    retained_tokens += key.len();
                    anyhow::ensure!(
                        retained_tokens <= 16_000_000,
                        "phase-origin retained context bound exceeded"
                    );
                    phase_source_index_room(source_refs, class_scratch, 1)?;
                    source_refs += 1;
                    let id = result.sources.len();
                    let key: Arc<[OrientedUnitig]> = key.into();
                    result.keys.insert(Arc::clone(&key), id);
                    result.key_paths.push(key);
                    result.horizons.push((0, 0));
                    result.source_placements.push(Vec::new());
                    result.sources.push(Vec::new());
                    result.support.push(0);
                    id
                };
                // Sources are visited in ID order; one Class contributes once
                // even when the footprint repeats or has an RC alias.
                // In the canonical key orientation, every matching Class
                // occurrence constrains at most these observed token overhangs.
                // Do not infer this token horizon from a base/span limit.
                for placement in &placements {
                    result.horizons[id].0 = result.horizons[id].0.max(placement.start);
                    result.horizons[id].1 = result.horizons[id]
                        .1
                        .max(class.path.len() - placement.start - result.key_paths[id].len());
                }
                // Every posting retains its Class-ID and slice reference.
                // Equal ordered position arrays have one physical allocation.
                phase_source_index_room(source_refs, class_scratch, 2)?;
                source_refs += 2;
                let scratch_positions = placements.len();
                let placements = intern_phase_source_placements(
                    placements,
                    &mut placement_sets,
                    &mut source_refs,
                    class_scratch,
                )?;
                class_scratch -= scratch_positions;
                result.source_placements[id].push(placements);
                result.sources[id].push(source);
                result.support[id] = result.support[id].saturating_add(result.weights[source]);
            }
        }
        // The construction-only interner is now unnecessary: ordered rows
        // own all position arrays. Release exactly its live Arc references.
        source_refs -= placement_sets.len();
        drop(placement_sets);
        result.anchor_inspections = anchor_inspections;
        let cache = result
            .cache
            .get_mut()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        cache.inspections = anchor_inspections;
        cache.memo_references = source_refs;
        Ok(result)
    }

    fn minimum_marker_span(&self, path: &[OrientedUnitig]) -> Option<usize> {
        if path.len() < 3 {
            return None;
        }
        path[1..path.len() - 1]
            .iter()
            .try_fold(self.k.checked_add(2)?, |span, unitig| {
                span.checked_add(*self.advances.get(unitig.id)?)
            })
    }

    // Every required occurrence is retained. None denotes unresolved geometry,
    // a missing incoming marker, or the explicit 64-token observation limit.
    // It cannot disappear and thereby certify a shorter local phase.
    fn required_windows(&self, path: &[OrientedUnitig]) -> Vec<Option<(usize, usize)>> {
        let mut windows = Vec::new();
        let mut nearest_merge = None;
        for (position, &unitig) in path.iter().enumerate() {
            let Some(&(incoming, outgoing)) = self
                .degrees
                .get(unitig.id * 2 + usize::from(unitig.forward))
            else {
                windows.push(None);
                continue;
            };
            if incoming > 1 {
                nearest_merge = Some(position);
            }
            if outgoing <= 1 || position + 1 >= path.len() {
                continue;
            }
            let Some(merge) = nearest_merge else {
                continue;
            };
            let Some(start) = merge.checked_sub(1) else {
                windows.push(None);
                continue;
            };
            let end = position + 2;
            windows.push(
                (end - start <= MAX_WITNESS_CONTEXT_UNITIGS
                    && path[start..end]
                        .iter()
                        .all(|unitig| self.positive_advance.get(unitig.id) == Some(&true)))
                .then_some((start, end)),
            );
        }
        // Consecutive informative chosen edges preserve earlier identity across
        // nested merges and forks. A nearer merge alone can forget that choice.
        let edges = path
            .windows(2)
            .enumerate()
            .filter_map(|(i, edge)| {
                let from = self
                    .degrees
                    .get(edge[0].id * 2 + usize::from(edge[0].forward))?;
                let to = self
                    .degrees
                    .get(edge[1].id * 2 + usize::from(edge[1].forward))?;
                (from.1 > 1 || to.0 > 1).then_some(i)
            })
            .collect::<Vec<_>>();
        for pair in edges.windows(2) {
            let start = pair[0];
            let end = pair[1] + 2;
            windows.push(
                (end - start <= MAX_WITNESS_CONTEXT_UNITIGS
                    && self.positive_advance.get(path[start].id) == Some(&true)
                    && self.positive_advance.get(path[end - 1].id) == Some(&true))
                .then_some((start, end)),
            );
        }
        windows.sort_unstable();
        windows.dedup();
        windows
    }

    fn observed_keys(&self, path: &[OrientedUnitig]) -> Vec<Vec<OrientedUnitig>> {
        self.required_windows(path)
            .into_iter()
            .flatten()
            .map(|(start, end)| canonical_path(path[start..end].to_vec()))
            .collect()
    }

    #[cfg(test)]
    fn source_matches_at(
        &self,
        path: &[OrientedUnitig],
        start: usize,
        end: usize,
        source: usize,
    ) -> bool {
        let Some(observed) = self.source_paths.get(&source) else {
            return false;
        };
        let origin = &path[start..end];
        if origin.len() > observed.len() {
            return false;
        }
        for reverse in [false, true] {
            let token = |i: usize| {
                if reverse {
                    observed[observed.len() - 1 - i].reverse()
                } else {
                    observed[i]
                }
            };
            for source_start in 0..=observed.len() - origin.len() {
                if !(0..origin.len()).all(|i| token(source_start + i) == origin[i]) {
                    continue;
                }
                let offset = start as isize - source_start as isize;
                if (0..observed.len()).all(|i| {
                    let j = i as isize + offset;
                    j < 0 || j >= path.len() as isize || path[j as usize] == token(i)
                }) {
                    return true;
                }
            }
        }
        false
    }

    fn whole_candidate_supported(&self, path: &[OrientedUnitig], floor: u32) -> bool {
        self.whole_candidate_support_result(path, floor)
            .unwrap_or(false)
    }

    fn whole_candidate_support_result(&self, path: &[OrientedUnitig], floor: u32) -> Result<bool> {
        let canonical = canonical_path(path.to_vec());
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        // The floor is fixed for this inference. Cache only its ordinary floor;
        // test callers of a different floor should receive their actual result.
        let context = self.intern_context(&canonical, &mut cache)?;
        let cache_key = (context, floor);
        if let Some(&found) = cache.whole_paths.get(&cache_key) {
            return Ok(found);
        }
        self.cache_reference_room(&mut cache, 1)?;
        let mut qualified = true;
        let mut observed_any = false;
        for candidate in [canonical.clone(), reverse_path(&canonical)] {
            for window in self.required_windows(&candidate) {
                observed_any = true;
                let Some((start, end)) = window else {
                    qualified = false;
                    break;
                };
                let key = canonical_path(candidate[start..end].to_vec());
                let Some(&id) = self.keys.get(key.as_slice()) else {
                    qualified = false;
                    break;
                };
                let pair_span_ok = self
                    .minimum_marker_span(&candidate[start..end])
                    .is_some_and(|span| span <= self.max_pair_fragment_bases);
                let mut pair_count = 0u32;
                let mut long_count = 0u32;
                let matched = self.match_occurrence(&candidate, start, end, id, &mut cache)?;
                for &source in matched.sources.iter() {
                    if pair_span_ok {
                        pair_count = pair_count.saturating_add(self.pair_counts[source]);
                    }
                    long_count = long_count.saturating_add(self.long_counts[source]);
                }
                if pair_count < floor.max(2) && long_count == 0 {
                    qualified = false;
                    break;
                }
            }
            if !qualified {
                break;
            }
        }
        let qualified = qualified && observed_any;
        self.cache_reference_room(&mut cache, 1)?;
        cache.memo_references += 1;
        cache.whole_paths.insert(cache_key, qualified);
        Ok(qualified)
    }

    #[cfg(test)]
    fn key_support(&self, key: usize) -> u32 {
        self.support[key]
    }

    fn check_bounds(&self) -> Result<()> {
        let cache = self
            .cache
            .lock()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        Ok(())
    }

    // Align the entire Class to each occurrence of the observed footprint.
    // Extension beyond a candidate endpoint is allowed; disagreement anywhere
    // in their overlap is not. Repeated/RC footprints are possible alignments,
    // never additional independent sources.
    #[cfg(test)]
    fn source_matches_origin(&self, path: &[OrientedUnitig], source: usize, key: usize) -> bool {
        let origin = &self.key_paths[key];
        if origin.len() > path.len() {
            return false;
        }
        for reverse in [false, true] {
            let token = |i: usize| {
                if reverse {
                    origin[origin.len() - 1 - i].reverse()
                } else {
                    origin[i]
                }
            };
            for (start, window) in path.windows(origin.len()).enumerate() {
                if window.iter().enumerate().all(|(i, &u)| u == token(i))
                    && self.source_matches_at(path, start, start + origin.len(), source)
                {
                    return true;
                }
            }
        }
        false
    }

    fn cache_reference_room(&self, cache: &mut PhaseOriginCache, added: usize) -> Result<()> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        let live = self.summary_refs.load(AtomicOrdering::Relaxed);
        if cache
            .memo_references
            .checked_add(live)
            .and_then(|n| n.checked_add(added))
            .is_none_or(|total| total > 32_000_000)
        {
            cache.failed = Some("phase-origin cached path-key reference bound exceeded");
            anyhow::bail!("phase-origin cached path-key reference bound exceeded");
        }
        Ok(())
    }

    // A deterministic balanced token rope is an exact string representation.
    // Equal arrays have equal roots; leaves store each oriented token once and
    // branches store only two child references. The original ephemeral array
    // still supplies every full-Class overlap check on a cache miss.
    fn intern_context(
        &self,
        context: &[OrientedUnitig],
        cache: &mut PhaseOriginCache,
    ) -> Result<usize> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        if context.is_empty() {
            return Ok(0);
        }
        if context.len() == 1 {
            if let Some(&id) = cache.token_leaves.get(&context[0]) {
                return Ok(id);
            }
            let Some(total) = cache
                .path_tokens
                .checked_add(1)
                .filter(|&n| n <= 16_000_000)
            else {
                cache.failed = Some("phase-origin cached path context bound exceeded");
                anyhow::bail!("phase-origin cached path context bound exceeded");
            };
            cache.path_tokens = total;
            cache.token_nodes += 1;
            let id = cache.token_nodes;
            cache.token_leaves.insert(context[0], id);
            return Ok(id);
        }
        let middle = context.len() / 2;
        let left = self.intern_context(&context[..middle], cache)?;
        let right = self.intern_context(&context[middle..], cache)?;
        if let Some(&id) = cache.token_branches.get(&(left, right)) {
            return Ok(id);
        }
        self.cache_reference_room(cache, 2)?;
        cache.memo_references += 2;
        cache.token_nodes += 1;
        let id = cache.token_nodes;
        cache.token_branches.insert((left, right), id);
        Ok(id)
    }

    fn intern_sources(
        &self,
        sources: Vec<usize>,
        cache: &mut PhaseOriginCache,
    ) -> Result<Arc<PhaseCompatibleSources>> {
        if let Some(found) = cache.source_sets.get(sources.as_slice()) {
            return Ok(Arc::clone(found));
        }
        cache.associations = cache.associations.saturating_add(sources.len());
        if cache.associations > 128_000_000 {
            cache.failed = Some("phase-origin pool compatibility bound exceeded");
            anyhow::bail!("phase-origin pool compatibility bound exceeded");
        }
        let support = sources
            .iter()
            .map(|&source| self.weights[source])
            .fold(0u32, u32::saturating_add);
        let sources: Arc<[usize]> = sources.into();
        let matched = Arc::new(PhaseCompatibleSources {
            sources: Arc::clone(&sources),
            support,
        });
        // Both the intern key and value share this single Class-ID allocation.
        cache.source_sets.insert(sources, Arc::clone(&matched));
        Ok(matched)
    }

    // A cached root describes exactly one oriented interval of the observed
    // Class. Concrete source and candidate anchors remain independently proved.
    // Root-ID equality reuses exact immutable strings, as the former boolean
    // memo reused candidate-root equality in its HashMap key.
    fn source_clip_root(
        &self,
        clip: PhaseSourceClip,
        cache: &mut PhaseOriginCache,
    ) -> Result<usize> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        let observed = &self.source_paths[&clip.source];
        anyhow::ensure!(
            clip.source_start <= observed.len()
                && clip.length <= observed.len() - clip.source_start,
            "invalid Class overlap"
        );
        if let Some(&root) = cache.source_clips.get(&clip) {
            let Some(hits) = cache.source_clip_hits.checked_add(1) else {
                cache.failed = Some("phase-origin source-clip query counter overflow");
                anyhow::bail!("phase-origin source-clip query counter overflow");
            };
            cache.source_clip_hits = hits;
            return Ok(root);
        }
        // Material source work is charged before reading/constructing the
        // oriented Class interval, even if its rope nodes already exist.
        let Some(inspections) = cache
            .inspections
            .checked_add(1)
            .filter(|&n| n <= 500_000_000)
        else {
            cache.failed = Some("phase-origin pool inspection bound exceeded");
            anyhow::bail!("phase-origin pool inspection bound exceeded");
        };
        cache.inspections = inspections;
        cache.overlap_inspections += 1;
        self.cache_reference_room(cache, 1)?;
        let end = clip.source_start + clip.length;
        let root = if clip.reverse {
            let oriented = observed[observed.len() - end..observed.len() - clip.source_start]
                .iter()
                .rev()
                .map(|token| token.reverse())
                .collect::<Vec<_>>();
            self.intern_context(&oriented, cache)?
        } else {
            self.intern_context(&observed[clip.source_start..end], cache)?
        };
        // Interning can consume the earlier available slot: recheck directly
        // before publishing the clip memo, not only before materialization.
        self.cache_reference_room(cache, 1)?;
        cache.memo_references += 1;
        cache.source_clips.insert(clip, root);
        Ok(root)
    }

    fn aligned_overlap_result(
        &self,
        source: usize,
        reverse: bool,
        source_start: usize,
        candidate: &[OrientedUnitig],
        cache: &mut PhaseOriginCache,
    ) -> Result<bool> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        let observed = self.source_clip_root(
            PhaseSourceClip {
                source,
                reverse,
                source_start,
                length: candidate.len(),
            },
            cache,
        )?;
        let proposed = self.intern_context(candidate, cache)?;
        // This is a cache identity query, not another material Class scan.
        // Both domains are cumulative; the 500M limit budgets material work,
        // not all CPU instructions. Overflow still invalidates the entire run.
        let Some(queries) = cache.root_equalities.checked_add(1) else {
            cache.failed = Some("phase-origin root equality query counter overflow");
            anyhow::bail!("phase-origin root equality query counter overflow");
        };
        cache.root_equalities = queries;
        Ok(observed == proposed)
    }

    // Every placement was indexed by exact full token-window equality for
    // this eligible (Class,key), in both orientations, including occurrences
    // that did not generate a required window. The candidate concrete anchor
    // was validated and canonicalized by match_occurrence before this call.
    // The memo certifies only equality of the clipped Class interval; it never
    // supplies an unverified anchor or lends votes from a different occurrence.
    fn source_overlap_result(
        &self,
        path: &[OrientedUnitig],
        origin_start: usize,
        key: usize,
        source: usize,
        placements: &[PhaseSourcePlacement],
        cache: &mut PhaseOriginCache,
    ) -> Result<bool> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        anyhow::ensure!(
            !placements.is_empty(),
            "phase source posting has no valid anchor"
        );
        let Some(queries) = cache.source_queries.checked_add(1) else {
            cache.failed = Some("phase-origin source query counter overflow");
            anyhow::bail!("phase-origin source query counter overflow");
        };
        cache.source_queries = queries;
        let observed = &self.source_paths[&source];
        // The whole Class is the exact indexed anchor in this special case.
        // Its comparison was charged while indexing. This is an existing
        // equality proof and is independent of the candidate's overhangs.
        if observed.len() == self.key_paths[key].len() {
            return Ok(true);
        }
        for placement in placements {
            let source_start = placement.start.saturating_sub(origin_start);
            let candidate_start = origin_start.saturating_sub(placement.start);
            let length = (observed.len() - source_start).min(path.len() - candidate_start);
            if self.aligned_overlap_result(
                source,
                placement.reverse,
                source_start,
                &path[candidate_start..candidate_start + length],
                cache,
            )? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn match_occurrence(
        &self,
        path: &[OrientedUnitig],
        start: usize,
        end: usize,
        key: usize,
        cache: &mut PhaseOriginCache,
    ) -> Result<Arc<PhaseCompatibleSources>> {
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        let origin = &self.key_paths[key];
        anyhow::ensure!(
            start <= end && end <= path.len() && end - start == origin.len(),
            "invalid phase-origin occurrence"
        );
        let reverse = path[start..end] != *origin.as_ref();
        anyhow::ensure!(
            !reverse
                || path[start..end]
                    .iter()
                    .zip(origin.iter().rev())
                    .all(|(&a, &b)| a == b.reverse()),
            "phase-origin occurrence does not match key"
        );
        let (left, right) = self.horizons[key];
        let (left, right) = if reverse {
            (right, left)
        } else {
            (left, right)
        };
        // No indexed Class can constrain tokens farther from this concrete
        // origin occurrence. Clipping at either candidate boundary and keeping
        // the occurrence offset preserves partial-Class overlap exactly; RC
        // swaps horizons before canonicalizing the context. Other occurrences
        // are queried separately and never certify this occurrence.
        let lo = start.saturating_sub(left);
        let hi = path.len().min(end.saturating_add(right));
        let context = if reverse {
            reverse_path(&path[lo..hi])
        } else {
            path[lo..hi].to_vec()
        };
        let projection = PhaseOriginProjection {
            key,
            origin_start: if reverse { hi - end } else { start - lo },
            context: self.intern_context(&context, cache)?,
        };
        if let Some(found) = cache.contexts.get(&projection) {
            return Ok(Arc::clone(found));
        }
        self.cache_reference_room(cache, 1)?;
        let mut sources = Vec::new();
        for (&source, placements) in self.sources[key].iter().zip(&self.source_placements[key]) {
            if self.source_overlap_result(
                &context,
                projection.origin_start,
                key,
                source,
                placements,
                cache,
            )? {
                sources.push(source);
            }
        }
        self.cache_reference_room(cache, 1)?;
        let matched = self.intern_sources(sources, cache)?;
        cache.memo_references += 1;
        cache.contexts.insert(projection, Arc::clone(&matched));
        Ok(matched)
    }

    fn match_key(
        &self,
        path: &[OrientedUnitig],
        key: usize,
        cache: &mut PhaseOriginCache,
    ) -> Result<Arc<PhaseCompatibleSources>> {
        let origin = &self.key_paths[key];
        let occurrences = path
            .windows(origin.len())
            .enumerate()
            .filter(|(_, window)| {
                *window == origin.as_ref()
                    || window
                        .iter()
                        .zip(origin.iter().rev())
                        .all(|(&a, &b)| a == b.reverse())
            })
            .map(|(start, _)| self.match_occurrence(path, start, start + origin.len(), key, cache));
        match collect_phase_source_union(occurrences)? {
            PhaseSourceUnion::Shared(found) => Ok(found),
            PhaseSourceUnion::Sorted(sources) => self.intern_sources(sources, cache),
        }
    }

    fn matched_origins(&self, path: &[OrientedUnitig]) -> Result<(Arc<PhaseOriginMatches>, usize)> {
        let canonical = canonical_path(path.to_vec());
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        let before = cache.inspections;
        let mut keys = self
            .observed_keys(&canonical)
            .into_iter()
            .filter_map(|key| self.keys.get(key.as_slice()).copied())
            .collect::<Vec<_>>();
        keys.sort_unstable();
        keys.dedup();
        let mut matched = Vec::new();
        for key in keys {
            let sources = self.match_key(&canonical, key, &mut cache)?;
            if sources.sources.is_empty() {
                continue;
            }
            matched.push(PhaseOriginMatch {
                key,
                sources: Arc::clone(&sources.sources),
                support: sources.support,
            });
        }
        // Charge only the live, physically allocated group summaries. Source
        // inspections remain cumulative and are never reset when a group drops.
        let length = matched.len();
        let mut live = self.summary_refs.load(AtomicOrdering::Relaxed);
        let total = loop {
            let Some(total) = live.checked_add(length).filter(|&total| {
                cache
                    .memo_references
                    .checked_add(total)
                    .is_some_and(|joint| joint <= 32_000_000)
            }) else {
                cache.failed = Some("phase-origin cached path-key reference bound exceeded");
                anyhow::bail!("phase-origin cached path-key reference bound exceeded");
            };
            match self.summary_refs.compare_exchange_weak(
                live,
                total,
                AtomicOrdering::Relaxed,
                AtomicOrdering::Relaxed,
            ) {
                Ok(_) => break total,
                Err(current) => live = current,
            }
        };
        cache.summary_ref_peak = cache.summary_ref_peak.max(total);
        let matched = Arc::new(PhaseOriginMatches {
            entries: matched.into_boxed_slice(),
            live_refs: Arc::clone(&self.summary_refs),
        });
        Ok((matched, cache.inspections - before))
    }

    fn empty_matches(&self) -> Arc<PhaseOriginMatches> {
        Arc::new(PhaseOriginMatches {
            entries: Box::new([]),
            live_refs: Arc::clone(&self.summary_refs),
        })
    }

    #[cfg(test)]
    fn key_support_result(&self, path: &[OrientedUnitig], key: usize) -> Result<u32> {
        let canonical = canonical_path(path.to_vec());
        if !self
            .observed_keys(&canonical)
            .iter()
            .any(|origin| self.keys.get(origin.as_slice()) == Some(&key))
        {
            return Ok(0);
        }
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        anyhow::ensure!(
            cache.failed.is_none(),
            "{}",
            cache.failed.unwrap_or_default()
        );
        Ok(self.match_key(path, key, &mut cache)?.support)
    }

    fn ending_support_result(
        &self,
        path: &[OrientedUnitig],
        start: usize,
        end: usize,
        key: usize,
        floor: u32,
    ) -> Result<u32> {
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| anyhow::anyhow!("phase-origin cache poisoned"))?;
        let matched = self.match_occurrence(path, start, end, key, &mut cache)?;
        if self.required_windows(path).contains(&Some((start, end))) {
            let span_ok = self
                .minimum_marker_span(&path[start..end])
                .is_some_and(|span| span <= self.max_pair_fragment_bases);
            let pairs = if span_ok {
                matched
                    .sources
                    .iter()
                    .map(|&source| self.pair_counts[source])
                    .fold(0u32, u32::saturating_add)
            } else {
                0
            };
            let longs = matched
                .sources
                .iter()
                .map(|&source| self.long_counts[source])
                .fold(0u32, u32::saturating_add);
            if pairs < floor.max(2) && longs == 0 {
                return Ok(0);
            }
        }
        Ok(matched.support)
    }

    #[cfg(test)]
    fn path_keys(&self, path: &[OrientedUnitig], floor: u32) -> Vec<usize> {
        self.matched_origins(path)
            .map(|(matches, _)| {
                matches
                    .iter()
                    .filter(|value| value.support >= floor)
                    .map(|value| value.key)
                    .collect()
            })
            .unwrap_or_default()
    }

    #[cfg(test)]
    fn path_sources(&self, path: &[OrientedUnitig], floor: u32) -> Vec<usize> {
        self.path_sources_bounded(path, floor, &mut 0).unwrap()
    }

    #[cfg(test)]
    fn path_sources_bounded(
        &self,
        path: &[OrientedUnitig],
        floor: u32,
        inspections: &mut usize,
    ) -> Result<Vec<usize>> {
        let (matched, work) = self.matched_origins(path)?;
        *inspections = inspections
            .checked_add(work)
            .ok_or_else(|| anyhow::anyhow!("phase-origin inspection count overflow"))?;
        anyhow::ensure!(
            *inspections <= 500_000_000,
            "phase-origin pool inspection bound exceeded"
        );
        let mut sources = matched
            .iter()
            .filter(|value| value.support >= floor)
            .flat_map(|value| value.sources.iter().copied())
            .collect::<Vec<_>>();
        sources.sort_unstable();
        sources.dedup();
        Ok(sources)
    }

    fn augment_choices(
        &self,
        mut ranked: Vec<(OrientedUnitig, u32)>,
        path: &[OrientedUnitig],
        choices: &[OrientedUnitig],
        floor: u32,
        ratio: f64,
    ) -> Vec<(OrientedUnitig, u32)> {
        let original_len = ranked.len();
        let original_best = ranked.first().copied();
        for &next in choices {
            if ranked.iter().any(|&(unitig, _)| unitig == next) {
                continue;
            }
            let mut extended = path.to_vec();
            extended.push(next);
            // Only a footprint ending at this edge can justify this choice.
            let mut nearest = None;
            for position in (0..path.len()).rev() {
                if self.degrees[path[position].id * 2 + usize::from(path[position].forward)].0 > 1 {
                    nearest = position.checked_sub(1);
                    break;
                }
            }
            let Some(start) = nearest else {
                continue;
            };
            if extended.len() - start > MAX_WITNESS_CONTEXT_UNITIGS
                || !extended[start..]
                    .iter()
                    .all(|unitig| self.positive_advance.get(unitig.id) == Some(&true))
            {
                continue;
            }
            let key = canonical_path(extended[start..].to_vec());
            let Some(&id) = self.keys.get(key.as_slice()) else {
                continue;
            };
            // This concrete ending occurrence must agree with the whole Class;
            // an earlier repeat of the same key cannot lend its votes here.
            let support = self
                .ending_support_result(&extended, start, extended.len(), id, floor)
                .unwrap_or_default();
            if support >= floor
                && original_best.is_none_or(|(_, best_support)| {
                    !ratio.is_finite() || best_support as f64 / support as f64 <= ratio
                })
            {
                ranked.push((next, support));
            }
        }
        // Every previous choice, support and position remains exactly intact.
        ranked[original_len..].sort_unstable_by(|left, right| {
            right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
        });
        ranked
    }
}

fn valid_graph_phase_source(graph: &UnitigGraph, path: &[OrientedUnitig]) -> bool {
    !path.is_empty()
        && path.iter().all(|unitig| unitig.id < graph.store.len())
        && path
            .windows(2)
            .all(|edge| graph.successors(edge[0]).contains(&edge[1]))
}

#[cfg(test)]
mod phase_origin_tests;

fn reverse_path(path: &[OrientedUnitig]) -> Vec<OrientedUnitig> {
    path.iter().rev().map(|unitig| unitig.reverse()).collect()
}

// Keep the short context and its count in the same hash table slot. Reserve
// an unused token for padding so different lengths cannot alias. Larger IDs
// retain their full usize value in a separate table, even on mixed paths.
type PhaseKey = [u32; MAX_PHASE_CONTEXT_UNITIGS + 1];

#[derive(Default)]
struct PhaseSupport {
    packed: HashMap<PhaseKey, u32>,
    wide: HashMap<Box<[OrientedUnitig]>, u32>,
}

impl PhaseSupport {
    #[inline]
    fn key(path: &[OrientedUnitig]) -> Option<PhaseKey> {
        let mut key = [u32::MAX; MAX_PHASE_CONTEXT_UNITIGS + 1];
        for (slot, u) in key.get_mut(..path.len())?.iter_mut().zip(path) {
            if u.id >= MAX_NARROW_UNITIG_ID {
                return None;
            }
            *slot = ((u.id as u32) << 1) | u32::from(u.forward);
        }
        Some(key)
    }

    fn add(&mut self, path: &[OrientedUnitig], weight: u32) {
        let count = match Self::key(path) {
            Some(key) => self.packed.entry(key).or_default(),
            None => self.wide.entry(path.into()).or_default(),
        };
        *count += weight;
    }

    fn index_path(&mut self, path: &[OrientedUnitig], weight: u32) {
        for length in 2..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS + 1) {
            for window in path.windows(length) {
                self.add(window, weight);
            }
        }
    }

    #[inline]
    fn get(&self, path: &[OrientedUnitig]) -> Option<&u32> {
        match Self::key(path) {
            Some(key) => self.packed.get(&key),
            None => self.wide.get(path),
        }
    }
}

struct PhaseIndex {
    support: Arc<PhaseSupport>,
    witnesses: Arc<WitnessIndex>,
    origins: Option<Arc<PhaseOriginIndex>>,
}

impl PhaseIndex {
    fn build(evidence: &EvidenceHypergraph, whole_path_witness: bool) -> Self {
        let mut support = PhaseSupport::default();
        let mut witnesses = WitnessIndex::default();
        let mut reverse = Vec::new();
        for class in &evidence.classes {
            if class.path.len() < 2 {
                continue;
            }
            let weight = class.total_support();
            support.index_path(&class.path, weight);
            if whole_path_witness && class.path.len() > MAX_PHASE_CONTEXT_UNITIGS + 1 {
                witnesses.insert_path(&class.path, weight);
            }
            reverse.clear();
            reverse.extend(class.path.iter().rev().map(|u| u.reverse()));
            if reverse != class.path {
                support.index_path(&reverse, weight);
                if whole_path_witness && reverse.len() > MAX_PHASE_CONTEXT_UNITIGS + 1 {
                    witnesses.insert_path(&reverse, weight);
                }
            }
        }
        for (&(left, right), &count) in &evidence.pair_links {
            let weight = count.saturating_mul(2);
            support.add(&[left, right], weight);
            support.add(&[right.reverse(), left.reverse()], weight);
        }
        if whole_path_witness {
            witnesses.finish();
        }
        Self {
            support: Arc::new(support),
            witnesses: Arc::new(witnesses),
            origins: None,
        }
    }

    fn support(&self, query: &[OrientedUnitig]) -> u32 {
        self.support.get(query).copied().unwrap_or(0)
    }

    // Local support queries span at most four context unitigs plus a
    // candidate. Borrow a slice of a stack buffer for the exact lookup.
    fn right_support(&self, context: &[OrientedUnitig], next: OrientedUnitig) -> u32 {
        let mut query = [next; MAX_PHASE_CONTEXT_UNITIGS + 1];
        query[..context.len()].copy_from_slice(context);
        self.support(&query[..=context.len()])
    }

    fn left_support(&self, previous: OrientedUnitig, context: &[OrientedUnitig]) -> u32 {
        let mut query = [previous; MAX_PHASE_CONTEXT_UNITIGS + 1];
        query[1..][..context.len()].copy_from_slice(context);
        self.support(&query[..=context.len()])
    }

    fn without_origins(&self) -> Self {
        Self {
            support: Arc::clone(&self.support),
            witnesses: Arc::clone(&self.witnesses),
            origins: None,
        }
    }

    fn without_witnesses(&self) -> Self {
        Self {
            support: Arc::clone(&self.support),
            witnesses: Arc::new(WitnessIndex::default()),
            origins: None,
        }
    }

    fn whole_path_right_choices(
        &self,
        path: &[OrientedUnitig],
        choices: &[OrientedUnitig],
        min_support: u32,
    ) -> Vec<(OrientedUnitig, u32)> {
        self.witnesses
            .rank_extensions(path.iter().copied(), choices, min_support)
    }

    fn whole_path_left_choices(
        &self,
        path: &[OrientedUnitig],
        choices: &[OrientedUnitig],
        min_support: u32,
    ) -> Vec<(OrientedUnitig, u32)> {
        if !self.witnesses.enabled || choices.is_empty() {
            return Vec::new();
        }
        let reversed = path.iter().rev().map(|unitig| unitig.reverse());
        let reversed_choices = choices
            .iter()
            .map(|unitig| unitig.reverse())
            .collect::<Vec<_>>();
        let ranked = self
            .witnesses
            .rank_extensions(reversed, &reversed_choices, min_support);
        ranked
            .into_iter()
            .map(|(unitig, support)| (unitig.reverse(), support))
            .collect()
    }
}

/// Most witness states have one successor. Keep that edge in the node rather
/// than allocating a minimum-capacity Vec for every internal trie state.
#[derive(Debug, Default)]
enum WitnessTransitions {
    #[default]
    Empty,
    One([(OrientedUnitig, usize); 1]),
    Many(Vec<(OrientedUnitig, usize)>),
}

impl WitnessTransitions {
    fn as_slice(&self) -> &[(OrientedUnitig, usize)] {
        match self {
            Self::Empty => &[],
            Self::One(edge) => edge,
            Self::Many(edges) => edges,
        }
    }

    fn push(&mut self, edge: (OrientedUnitig, usize)) {
        match self {
            Self::Empty => *self = Self::One([edge]),
            Self::One([first]) => {
                let mut edges = Vec::with_capacity(2);
                edges.push(*first);
                edges.push(edge);
                *self = Self::Many(edges);
            }
            Self::Many(edges) => edges.push(edge),
        }
    }

    fn sort(&mut self) {
        if let Self::Many(edges) = self {
            edges.sort_unstable_by_key(|entry| entry.0);
        }
    }

    fn allocated_bytes(&self) -> usize {
        match self {
            Self::Many(edges) => edges.capacity() * size_of::<(OrientedUnitig, usize)>(),
            Self::Empty | Self::One(_) => 0,
        }
    }
}

#[derive(Debug, Default)]
struct WitnessNode {
    transitions: WitnessTransitions,
    failure: usize,
    depth: usize,
    support: u64,
}

#[derive(Debug)]
struct WitnessIndex {
    nodes: Vec<WitnessNode>,
    build_transitions: HashMap<(usize, OrientedUnitig), usize>,
    enabled: bool,
}

impl Default for WitnessIndex {
    fn default() -> Self {
        Self {
            nodes: vec![WitnessNode::default()],
            build_transitions: HashMap::new(),
            enabled: false,
        }
    }
}

impl WitnessIndex {
    /// Index one complete observed read/fragment path.  All evidence classes are
    /// seeds, so failure links can chain the suffix of an extending candidate to
    /// the prefix of another witness without materializing every O(L^2)
    /// substring.  This keeps index construction linear in threaded evidence.
    fn insert_path(&mut self, path: &[OrientedUnitig], weight: u32) {
        if path.is_empty() || weight == 0 {
            return;
        }
        self.enabled = true;
        let mut node = 0_usize;
        for &unitig in path.iter().take(MAX_WITNESS_CONTEXT_UNITIGS) {
            let key = (node, unitig);
            let child = if let Some(&child) = self.build_transitions.get(&key) {
                child
            } else {
                let child = self.nodes.len();
                let depth = self.nodes[node].depth + 1;
                self.nodes.push(WitnessNode {
                    depth,
                    ..WitnessNode::default()
                });
                self.nodes[node].transitions.push((unitig, child));
                self.build_transitions.insert(key, child);
                child
            };
            node = child;
            self.nodes[node].support = self.nodes[node].support.saturating_add(weight as u64);
        }
    }

    fn finish(&mut self) {
        if !self.enabled {
            return;
        }
        for node in &mut self.nodes {
            node.transitions.sort();
        }
        self.build_transitions.clear();
        self.build_transitions.shrink_to_fit();
        let mut pending = VecDeque::new();
        for index in 0..self.nodes[0].transitions.as_slice().len() {
            let child = self.nodes[0].transitions.as_slice()[index].1;
            self.nodes[child].failure = 0;
            pending.push_back(child);
        }
        while let Some(parent) = pending.pop_front() {
            // Edges remain immutable after sorting; copy one edge at a time so
            // failure-link construction does not allocate a Vec per state.
            for index in 0..self.nodes[parent].transitions.as_slice().len() {
                let (token, child) = self.nodes[parent].transitions.as_slice()[index];
                let mut failure = self.nodes[parent].failure;
                while failure != 0 && self.transition(failure, token).is_none() {
                    failure = self.nodes[failure].failure;
                }
                if let Some(target) = self.transition(failure, token) {
                    if target != child {
                        failure = target;
                    }
                }
                self.nodes[child].failure = failure;
                pending.push_back(child);
            }
        }
    }

    fn rank_extensions<I>(
        &self,
        path: I,
        choices: &[OrientedUnitig],
        min_support: u32,
    ) -> Vec<(OrientedUnitig, u32)>
    where
        I: ExactSizeIterator<Item = OrientedUnitig>,
    {
        if !self.enabled || choices.is_empty() {
            return Vec::new();
        }
        let skip = path.len().saturating_sub(MAX_WITNESS_CONTEXT_UNITIGS - 1);
        let mut state = 0_usize;
        for unitig in path.skip(skip) {
            state = self.advance(state, unitig);
        }
        let mut ranked = choices
            .iter()
            .map(|&unitig| {
                let next = self.advance(state, unitig);
                let node = &self.nodes[next];
                (unitig, node.support.min(u32::MAX as u64) as u32, node.depth)
            })
            .filter(|(_, support, depth)| *depth >= 2 && *support >= min_support)
            .collect::<Vec<_>>();
        let Some(max_depth) = ranked.iter().map(|entry| entry.2).max() else {
            return Vec::new();
        };
        ranked.retain(|entry| entry.2 == max_depth);
        ranked.sort_unstable_by(|left, right| {
            right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
        });
        ranked
            .into_iter()
            .map(|(unitig, support, _)| (unitig, support))
            .collect()
    }

    fn advance(&self, mut state: usize, token: OrientedUnitig) -> usize {
        loop {
            if let Some(next) = self.transition(state, token) {
                return next;
            }
            if state == 0 {
                return 0;
            }
            state = self.nodes[state].failure;
        }
    }

    fn transition(&self, state: usize, token: OrientedUnitig) -> Option<usize> {
        let transitions = self.nodes[state].transitions.as_slice();
        transitions
            .binary_search_by_key(&token, |entry| entry.0)
            .ok()
            .map(|index| transitions[index].1)
    }

    fn memory_bytes(&self) -> usize {
        self.nodes.capacity() * size_of::<WitnessNode>()
            + self
                .nodes
                .iter()
                .map(|node| node.transitions.allocated_bytes())
                .sum::<usize>()
    }
}

fn choose_ranked(
    mut ranked: Vec<(OrientedUnitig, u32)>,
    min_support: u32,
    min_ratio: f64,
) -> Option<OrientedUnitig> {
    ranked.sort_unstable_by(|left, right| right.1.cmp(&left.1).then(left.0.cmp(&right.0)));
    let &(best, best_support) = ranked.first()?;
    let runner_up = ranked.get(1).map(|value| value.1).unwrap_or(0);
    if best_support < min_support {
        return None;
    }
    if runner_up > 0 && best_support as f64 / (runner_up as f64) < min_ratio {
        return None;
    }
    Some(best)
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
struct PathTransitionEvidence {
    ambiguous: usize,
    min_support: u32,
    non_dominant: usize,
    unsupported: usize,
}

fn path_transition_evidence<P: UnitigPathView + ?Sized>(
    path: &P,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    min_support: u32,
    min_ratio: f64,
) -> PathTransitionEvidence {
    let mut result = PathTransitionEvidence::default();
    let mut observed_minimum = u32::MAX;
    for transition in 0..path.unitig_len().saturating_sub(1) {
        let outgoing = graph.successors(path.unitig_at(transition));
        let incoming = graph.predecessors(path.unitig_at(transition + 1));
        if outgoing.len() <= 1 && incoming.len() <= 1 {
            continue;
        }
        result.ambiguous += 1;
        let directions = [
            (outgoing.len() > 1)
                .then(|| rank_right_transition(path, transition, outgoing, phase_index)),
            (incoming.len() > 1)
                .then(|| rank_left_transition(path, transition, incoming, phase_index)),
        ];
        let chosen_support = directions
            .iter()
            .flatten()
            .map(|&(chosen, _)| chosen)
            .min()
            .unwrap_or(0);
        observed_minimum = observed_minimum.min(chosen_support);
        let unsupported = directions
            .iter()
            .flatten()
            .any(|&(chosen, _)| chosen < min_support);
        let non_dominant = directions.iter().flatten().any(|&(chosen, runner_up)| {
            chosen < min_support
                || (runner_up > 0 && chosen as f64 / (runner_up as f64) < min_ratio)
        });
        result.unsupported += usize::from(unsupported);
        result.non_dominant += usize::from(non_dominant);
    }
    result.min_support = if observed_minimum == u32::MAX {
        0
    } else {
        observed_minimum
    };
    result
}

fn rank_right_transition<P: UnitigPathView + ?Sized>(
    path: &P,
    transition: usize,
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
) -> (u32, u32) {
    let chosen = path.unitig_at(transition + 1);
    let prefix_len = transition + 1;
    for context_len in (1..=prefix_len.min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let mut query = [chosen; MAX_PHASE_CONTEXT_UNITIGS + 1];
        for (i, unitig) in query[..context_len].iter_mut().enumerate() {
            *unitig = path.unitig_at(prefix_len - context_len + i);
        }
        let mut chosen_support = 0;
        let mut runner_up = 0;
        for &next in choices {
            query[context_len] = next;
            let support = phase_index.support(&query[..=context_len]);
            if next == chosen {
                chosen_support = support;
            } else {
                runner_up = runner_up.max(support);
            }
        }
        if chosen_support > 0 || runner_up > 0 {
            return (chosen_support, runner_up);
        }
    }
    (0, 0)
}

fn rank_left_transition<P: UnitigPathView + ?Sized>(
    path: &P,
    transition: usize,
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
) -> (u32, u32) {
    let chosen = path.unitig_at(transition);
    let suffix_start = transition + 1;
    let suffix_len = path.unitig_len() - suffix_start;
    for context_len in (1..=suffix_len.min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let mut query = [chosen; MAX_PHASE_CONTEXT_UNITIGS + 1];
        for (i, unitig) in query[1..=context_len].iter_mut().enumerate() {
            *unitig = path.unitig_at(suffix_start + i);
        }
        let mut chosen_support = 0;
        let mut runner_up = 0;
        for &previous in choices {
            query[0] = previous;
            let support = phase_index.support(&query[..=context_len]);
            if previous == chosen {
                chosen_support = support;
            } else {
                runner_up = runner_up.max(support);
            }
        }
        if chosen_support > 0 || runner_up > 0 {
            return (chosen_support, runner_up);
        }
    }
    (0, 0)
}

fn evidence_score(read_support: u32, pair_support: u32, long_support: u32) -> f64 {
    (1.0 + read_support as f64).ln()
        + 1.5 * (1.0 + pair_support as f64).ln()
        + 2.0 * (1.0 + long_support as f64).ln()
}

fn confidence_from_base(base: f64, ambiguous: usize) -> f64 {
    let raw = base - ambiguous as f64 * 0.75;
    1.0 / (1.0 + (-raw).exp())
}

fn merge_transcript(existing: &mut Transcript, other: &Transcript) {
    existing.read_support = existing.read_support.saturating_add(other.read_support);
    existing.pair_support = existing.pair_support.saturating_add(other.pair_support);
    existing.long_support = existing.long_support.saturating_add(other.long_support);
    if tier_rank(other.tier) < tier_rank(existing.tier) {
        existing.tier = other.tier;
    }
    existing.confidence = existing.confidence.max(other.confidence);
    existing.ambiguous_transitions = existing
        .ambiguous_transitions
        .min(other.ambiguous_transitions);
    existing.min_ambiguous_transition_support = existing
        .min_ambiguous_transition_support
        .max(other.min_ambiguous_transition_support);
    existing.non_dominant_transitions = existing
        .non_dominant_transitions
        .min(other.non_dominant_transitions);
    existing.unsupported_ambiguous_transitions = existing
        .unsupported_ambiguous_transitions
        .min(other.unsupported_ambiguous_transitions);
}

fn fit_abundances(
    transcripts: &mut [Transcript],
    evidence: &EvidenceHypergraph,
    iterations: usize,
) -> usize {
    if transcripts.is_empty() {
        return 0;
    }
    let max_unitig = transcripts
        .iter()
        .flat_map(|transcript| transcript.path.iter().map(|unitig| unitig.id))
        .max()
        .unwrap_or(0);
    let mut by_unitig = vec![Vec::<usize>::new(); max_unitig + 1];
    for (transcript_index, transcript) in transcripts.iter().enumerate() {
        for unitig in &transcript.path {
            let posting = &mut by_unitig[unitig.id];
            if posting.last() != Some(&transcript_index) {
                posting.push(transcript_index);
            }
        }
    }
    // These lists are traversed together on every EM iteration. Store their
    // members contiguously and keep the exclusive end of each nonempty list.
    let mut members = Vec::new();
    let mut classes = Vec::new();
    for class in &evidence.classes {
        // Containment requires every evidence unitig to occur in the
        // transcript. Start from the rarest unitig's posting list.
        let Some(candidates) = class
            .path
            .iter()
            .filter_map(|unitig| by_unitig.get(unitig.id))
            .min_by_key(|indices| indices.len())
        else {
            continue;
        };
        let start = members.len();
        let mut matches = path_matcher(&class.path);
        members.extend(
            candidates
                .iter()
                .copied()
                .filter(|&index| matches(&transcripts[index].path)),
        );
        if members.len() != start {
            classes.push((members.len(), class.total_support() as f64));
        }
    }
    drop(by_unitig);
    let mut abundance = vec![1.0 / transcripts.len() as f64; transcripts.len()];
    let mut next = Vec::new();
    for _ in 0..iterations {
        next.clear();
        next.resize(transcripts.len(), 0.0);
        let mut start = 0;
        for &(end, count) in &classes {
            let compatible = &members[start..end];
            start = end;
            let denominator = compatible
                .iter()
                .map(|&index| abundance[index])
                .sum::<f64>();
            if denominator <= f64::EPSILON {
                continue;
            }
            for &index in compatible {
                next[index] += count * abundance[index] / denominator;
            }
        }
        let total = next.iter().sum::<f64>();
        if total <= f64::EPSILON {
            break;
        }
        for value in &mut next {
            *value /= total;
        }
        std::mem::swap(&mut abundance, &mut next);
    }
    for (transcript, abundance) in transcripts.iter_mut().zip(abundance) {
        transcript.abundance = abundance;
    }
    classes.len()
}

fn prune_competitively_unexplained(transcripts: &mut Vec<Transcript>, min_abundance: f64) -> usize {
    if min_abundance <= 0.0 {
        return 0;
    }
    let before = transcripts.len();
    transcripts.retain(|transcript| {
        transcript.tier == ConfidenceTier::High || transcript.abundance >= min_abundance
    });
    before.saturating_sub(transcripts.len())
}

// All candidates for one evidence class share a needle. Build its reverse
// only on the first forward miss and reuse it for contiguous slice comparisons.
fn path_matcher(needle: &[OrientedUnitig]) -> impl FnMut(&[OrientedUnitig]) -> bool + '_ {
    let mut reverse = Vec::new();
    move |container| {
        if needle.is_empty() || needle.len() > container.len() {
            return false;
        }
        if container
            .windows(needle.len())
            .any(|window| window == needle)
        {
            return true;
        }
        if needle.len() == 1 {
            return container.contains(&needle[0].reverse());
        }
        if reverse.is_empty() {
            reverse.extend(needle.iter().rev().map(|unitig| unitig.reverse()));
        }
        container
            .windows(reverse.len())
            .any(|window| window == reverse)
    }
}

fn canonical_path(path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    let reverse = path
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect::<Vec<_>>();
    match reverse.cmp(&path) {
        Ordering::Less => reverse,
        _ => path,
    }
}

fn tier_rank(tier: ConfidenceTier) -> u8 {
    match tier {
        ConfidenceTier::High => 0,
        ConfidenceTier::Discovery => 1,
        ConfidenceTier::Fragment => 2,
    }
}

#[cfg(test)]
mod tests {
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, UnitigGraph};

    use super::*;

    fn packing_fixture_paths() -> Vec<Vec<OrientedUnitig>> {
        let unitig = |id, forward| OrientedUnitig { id, forward };
        let a = unitig(0, false);
        let b = unitig(1, true);
        let boundary = unitig(MAX_NARROW_UNITIG_ID, true);
        vec![
            vec![],
            vec![a],
            vec![a.reverse()],
            vec![a, b],
            vec![a, b.reverse()],
            vec![b, a, b],
            vec![a, b, b.reverse(), a.reverse()],
            vec![boundary.reverse(), boundary],
            vec![unitig(MAX_NARROW_UNITIG_ID + 1, false), a],
            vec![unitig(usize::MAX, false), unitig(usize::MAX, true)],
        ]
    }

    #[test]
    fn candidate_path_narrow_packing_discards_wide_spare_allocation() {
        let mut original = Vec::with_capacity(4096);
        for id in 0..18 {
            original.push(OrientedUnitig {
                id,
                forward: id % 2 != 0,
            });
        }
        let original_bytes = original.capacity() * std::mem::size_of::<OrientedUnitig>();
        let expected = original.clone();
        let packed = CandidatePath::from(original);
        let CandidatePath::Narrow(words) = &packed else {
            panic!("ordinary IDs must be narrow")
        };
        assert_eq!(words.capacity(), expected.len());
        assert_eq!(packed.retained_heap_bytes(), expected.len() * 4);
        assert!(packed.retained_heap_bytes() < original_bytes);
        assert_eq!(packed.iter().collect::<Vec<_>>(), expected);
        assert_eq!(format!("{packed:?}"), format!("{expected:?}"));
        assert_eq!(packed.into_vec(), expected);
    }

    #[test]
    fn candidate_path_wide_fallback_preserves_original_buffer_and_large_ids() {
        let mut original = Vec::with_capacity(17);
        original.extend([
            OrientedUnitig {
                id: 0,
                forward: false,
            },
            OrientedUnitig {
                id: MAX_NARROW_UNITIG_ID,
                forward: true,
            },
            OrientedUnitig {
                id: MAX_NARROW_UNITIG_ID + 1,
                forward: false,
            },
            OrientedUnitig {
                id: usize::MAX,
                forward: true,
            },
        ]);
        let pointer = original.as_ptr();
        let capacity = original.capacity();
        let expected = original.clone();
        let path = CandidatePath::from(original);
        let CandidatePath::Wide(wide) = &path else {
            panic!("out-of-range IDs must be wide")
        };
        assert_eq!(wide.as_ptr(), pointer);
        assert_eq!(wide.capacity(), capacity);
        assert_eq!(
            path.retained_heap_bytes(),
            capacity * std::mem::size_of::<OrientedUnitig>()
        );
        assert_eq!(path.iter().collect::<Vec<_>>(), expected);
        let unpacked = path.into_vec();
        assert_eq!(unpacked.as_ptr(), pointer);
        assert_eq!(unpacked.capacity(), capacity);
        assert_eq!(unpacked, expected);
    }

    #[test]
    fn candidate_path_boundary_bits_and_usize_max_roundtrip_without_truncation() {
        let boundary = vec![
            OrientedUnitig {
                id: MAX_NARROW_UNITIG_ID,
                forward: false,
            },
            OrientedUnitig {
                id: MAX_NARROW_UNITIG_ID,
                forward: true,
            },
        ];
        let packed = CandidatePath::from(boundary.clone());
        let CandidatePath::Narrow(words) = &packed else {
            panic!("boundary ID must fit")
        };
        assert_eq!(words, &[u32::MAX - 1, u32::MAX]);
        assert_eq!(packed.iter().collect::<Vec<_>>(), boundary);
        for forward in [false, true] {
            let original = vec![OrientedUnitig {
                id: usize::MAX,
                forward,
            }];
            let path = CandidatePath::from(original.clone());
            assert!(matches!(path, CandidatePath::Wide(_)));
            assert_eq!(path.clone().into_vec(), original);
            assert_eq!(
                path.reverse_complement().into_vec()[0],
                original[0].reverse()
            );
        }
    }

    #[test]
    fn candidate_path_iterators_match_slice_cursor_and_double_ended_contract() {
        let original = (0..40)
            .map(|id| OrientedUnitig {
                id: id % 7,
                forward: id % 3 == 0,
            })
            .collect::<Vec<_>>();
        for path in [
            CandidatePath::from(original.clone()),
            CandidatePath::Wide(original.clone()),
        ] {
            assert_eq!(path.iter().collect::<Vec<_>>(), original);
            assert_eq!(
                path.iter().rev().collect::<Vec<_>>(),
                original.iter().rev().copied().collect::<Vec<_>>()
            );
            let mut expected = original.iter().copied();
            let mut actual = path.iter();
            assert_eq!(actual.size_hint(), expected.size_hint());
            assert_eq!(actual.next(), expected.next());
            assert_eq!(actual.next_back(), expected.next_back());
            assert_eq!(actual.nth(3), expected.nth(3));
            assert_eq!(actual.nth_back(2), expected.nth_back(2));
            assert_eq!(actual.len(), expected.len());
            assert_eq!(
                actual.clone().collect::<Vec<_>>(),
                expected.clone().collect::<Vec<_>>()
            );
            assert_eq!(
                actual.by_ref().collect::<Vec<_>>(),
                expected.by_ref().collect::<Vec<_>>()
            );
            assert_eq!(actual.next(), None);
            assert_eq!(actual.next_back(), None);
            assert_eq!(actual.size_hint(), (0, Some(0)));
        }
    }

    #[derive(Default)]
    struct HashWriteTrace(Vec<Vec<u8>>);

    impl Hasher for HashWriteTrace {
        fn finish(&self) -> u64 {
            0
        }
        fn write(&mut self, bytes: &[u8]) {
            self.0.push(bytes.to_vec());
        }
    }

    fn hash_write_trace<T: Hash + ?Sized>(value: &T) -> Vec<Vec<u8>> {
        let mut state = HashWriteTrace::default();
        value.hash(&mut state);
        state.0
    }

    #[test]
    fn candidate_path_order_equality_and_hash_stream_match_wide_vec() {
        let paths = packing_fixture_paths();
        for original in &paths {
            let packed = CandidatePath::from(original.clone());
            let wide = CandidatePath::Wide(original.clone());
            assert_eq!(packed, wide);
            assert_eq!(hash_write_trace(&packed), hash_write_trace(original));
            assert_eq!(hash_write_trace(&wide), hash_write_trace(original));
            assert_eq!(format!("{packed:?}"), format!("{original:?}"));
            for other in &paths {
                let next = CandidatePath::from(other.clone());
                let next_wide = CandidatePath::Wide(other.clone());
                assert_eq!(packed.cmp(&next), original.cmp(other));
                assert_eq!(packed.cmp(&next_wide), original.cmp(other));
                assert_eq!(wide.cmp(&next), original.cmp(other));
                assert_eq!(packed == next_wide, original == other);
            }
        }
        let mut keys = HashMap::new();
        for (index, original) in paths.iter().enumerate() {
            keys.insert(CandidatePath::from(original.clone()), index);
        }
        for (index, original) in paths.iter().enumerate() {
            assert_eq!(
                keys.get(&CandidatePath::Wide(original.clone())),
                Some(&index)
            );
        }
    }

    #[test]
    fn candidate_path_rc_canonical_and_containment_match_original_vec() {
        for original in packing_fixture_paths() {
            let expected_reverse = original
                .iter()
                .rev()
                .map(|u| u.reverse())
                .collect::<Vec<_>>();
            let mut needles = packing_fixture_paths();
            for start in 0..original.len() {
                for end in start + 1..=original.len() {
                    needles.push(original[start..end].to_vec());
                    needles.push(
                        original[start..end]
                            .iter()
                            .rev()
                            .map(|u| u.reverse())
                            .collect(),
                    );
                }
            }
            for path in [
                CandidatePath::from(original.clone()),
                CandidatePath::Wide(original.clone()),
            ] {
                assert_eq!(
                    path.clone().reverse_complement().into_vec(),
                    expected_reverse
                );
                assert_eq!(path.clone().reverse_complement().reverse_complement(), path);
                assert_eq!(
                    path.clone().canonical().into_vec(),
                    canonical_path(original.clone())
                );
                for needle in &needles {
                    assert_eq!(
                        path.contains_path(needle),
                        contains_path_tests::frozen_contains_path(&original, needle),
                        "container {original:?}, query {needle:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn phase_support_preserves_lengths_orientations_and_wide_ids() {
        let unit = |id| OrientedUnitig { id, forward: true };
        let a = unit(0);
        let b = unit(MAX_NARROW_UNITIG_ID - 1);
        let pad = unit(MAX_NARROW_UNITIG_ID);
        let high = unit(usize::MAX);
        let mut support = PhaseSupport::default();
        for (i, path) in [
            vec![a, b],
            vec![a, b, pad],
            vec![a, b, pad.reverse()],
            vec![a, b, high],
            vec![a, b, high.reverse()],
            vec![b, a],
            vec![a, b.reverse()],
            vec![a, b, a, b, a],
            vec![a, b, a, b, a, b],
        ]
        .iter()
        .enumerate()
        {
            support.add(path, i as u32 + 1);
            assert_eq!(support.get(path), Some(&(i as u32 + 1)));
        }
        support.add(&[a, b], 7);
        assert_eq!(support.get(&[a, b]), Some(&8));
        assert_eq!(support.get(&[a, b, pad]), Some(&2));
        assert_eq!(support.get(&[a, b, a]), None);
        assert_eq!(support.packed.len(), 4);
        assert_eq!(support.wide.len(), 5);
    }

    #[test]
    fn phase_index_matches_vec_counts_in_both_directions() {
        let mut evidence = EvidenceHypergraph::default();
        let unit = |id| OrientedUnitig { id, forward: true };
        let a = unit(0);
        let b = unit(3);
        let mut expected = HashMap::<Vec<OrientedUnitig>, u32>::new();
        for path in [
            vec![],
            vec![a],
            vec![a, a.reverse()],
            vec![a, b, a, b, a, b, a],
            vec![a, b, unit(MAX_NARROW_UNITIG_ID), unit(usize::MAX), b, a],
        ] {
            evidence.classes.push(mintx_evidence::EvidenceClass {
                path: path.clone(),
                read_support: 1,
                pair_support: 2,
                long_support: 1,
            });
            let reverse = reverse_path(&path);
            for direction in std::iter::once(&path).chain((reverse != path).then_some(&reverse)) {
                for len in 2..=MAX_PHASE_CONTEXT_UNITIGS + 1 {
                    for slice in direction.windows(len) {
                        *expected.entry(slice.to_vec()).or_default() += 9;
                    }
                }
            }
        }
        for (left, right) in [(a, b), (a, a.reverse()), (b, unit(usize::MAX))] {
            evidence.pair_links.insert((left, right), 3);
            *expected.entry(vec![left, right]).or_default() += 6;
            *expected
                .entry(vec![right.reverse(), left.reverse()])
                .or_default() += 6;
        }
        for witnesses in [false, true] {
            let phase = PhaseIndex::build(&evidence, witnesses);
            assert_eq!(
                phase.support.packed.len() + phase.support.wide.len(),
                expected.len()
            );
            for (path, &weight) in &expected {
                assert_eq!(phase.support(path), weight, "{path:?}");
            }
        }
    }

    #[test]
    fn candidate_path_short_context_support_matches_frozen_slice_oracle() {
        let paths = vec![
            (0..9)
                .map(|id| OrientedUnitig {
                    id: id % 5,
                    forward: id % 3 == 0,
                })
                .collect::<Vec<_>>(),
            vec![
                OrientedUnitig {
                    id: usize::MAX,
                    forward: true,
                },
                OrientedUnitig {
                    id: MAX_NARROW_UNITIG_ID + 1,
                    forward: false,
                },
            ],
        ];
        for original in paths {
            let mut support = HashMap::new();
            for transition in 0..original.len() - 1 {
                for context_len in 1..=(transition + 1).min(MAX_PHASE_CONTEXT_UNITIGS) {
                    let start = transition + 1 - context_len;
                    let query = original[start..=transition + 1].to_vec();
                    if (transition + context_len) % 3 != 0 {
                        support.insert(query.clone(), (context_len * 3 + transition + 1) as u32);
                    }
                    let mut competing = query;
                    *competing.last_mut().unwrap() = original[transition + 1].reverse();
                    if (transition + context_len) % 2 == 0 {
                        support.insert(competing, (context_len + transition + 1) as u32);
                    }
                }
                for context_len in
                    1..=(original.len() - transition - 1).min(MAX_PHASE_CONTEXT_UNITIGS)
                {
                    let query = original[transition..transition + context_len + 1].to_vec();
                    if (transition + context_len) % 2 == 0 {
                        support.insert(query.clone(), (context_len * 5 + transition + 1) as u32);
                    }
                    let mut competing = query;
                    competing[0] = original[transition].reverse();
                    if (transition + context_len) % 3 != 0 {
                        support.insert(competing, (context_len * 2 + transition + 1) as u32);
                    }
                }
            }
            support.insert(original.clone(), u32::MAX);
            let mut counts = PhaseSupport::default();
            for (query, &weight) in &support {
                counts.add(query, weight);
            }
            let phase = PhaseIndex {
                support: Arc::new(counts),
                witnesses: Arc::new(WitnessIndex::default()),
                origins: None,
            };
            for len in 2..=original.len().min(MAX_PHASE_CONTEXT_UNITIGS + 1) {
                for query in original.windows(len) {
                    let expected = support.get(query).copied().unwrap_or(0);
                    assert_eq!(phase.support(query), expected);
                    assert_eq!(
                        phase.right_support(&query[..len - 1], query[len - 1]),
                        expected
                    );
                    assert_eq!(phase.left_support(query[0], &query[1..]), expected);
                }
            }
            for path in [
                CandidatePath::from(original.clone()),
                CandidatePath::Wide(original.clone()),
            ] {
                for transition in 0..original.len() - 1 {
                    let right = [original[transition + 1], original[transition + 1].reverse()];
                    let left = [original[transition], original[transition].reverse()];
                    assert_eq!(
                        rank_right_transition(&path, transition, &right, &phase),
                        frozen_rank_right_transition(&original, transition, &right, &phase)
                    );
                    assert_eq!(
                        rank_left_transition(&path, transition, &left, &phase),
                        frozen_rank_left_transition(&original, transition, &left, &phase)
                    );
                }
            }
        }
    }

    fn packing_graph_fixture() -> UnitigGraph {
        let sequences: [&[u8]; 3] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA", b"AAACCCGGGTAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        UnitigGraph::build(&graph).unwrap()
    }

    #[test]
    fn candidate_path_span_and_transition_risk_match_frozen_graph_oracle() {
        let graph = packing_graph_fixture();
        let mut paths = vec![vec![]];
        for id in 0..graph.store.len() {
            for forward in [false, true] {
                let start = OrientedUnitig { id, forward };
                paths.push(vec![start]);
                for &next in graph.successors(start) {
                    let mut path = vec![start, next];
                    for _ in 0..6 {
                        let Some(&next) = graph.successors(*path.last().unwrap()).first() else {
                            break;
                        };
                        path.push(next);
                    }
                    paths.push(path);
                }
            }
        }
        let mut evidence = EvidenceHypergraph::default();
        for path in paths.iter().filter(|path| !path.is_empty()) {
            evidence.add_read(path.clone());
            evidence.add_read(path.clone());
        }
        let phase = PhaseIndex::build(&evidence, true);
        let mut ambiguous = 0;
        for original in paths {
            let expected = frozen_path_transition_evidence(&original, &graph, &phase, 2, 1.5);
            ambiguous += expected.ambiguous;
            for path in [
                CandidatePath::from(original.clone()),
                CandidatePath::Wide(original.clone()),
            ] {
                assert_eq!(path.span(&graph, 5), candidate_span(&original, &graph, 5));
                assert_eq!(
                    path_transition_evidence(&path, &graph, &phase, 2, 1.5),
                    expected
                );
                assert_eq!(
                    graph.materialize_path(&path.into_vec(), 5).unwrap(),
                    graph.materialize_path(&original, 5).unwrap()
                );
            }
        }
        assert!(
            ambiguous > 0,
            "fixture must exercise branch transition risk"
        );
    }

    fn candidate_metadata(
        path: CandidatePath,
        safe: bool,
        read_support: u32,
        pair_support: u32,
        long_support: u32,
    ) -> Candidate {
        Candidate {
            path,
            safe,
            evidence_supported: read_support > 0 || pair_support > 0 || long_support > 0,
            confidence_base: evidence_score(read_support, pair_support, long_support),
            read_support,
            pair_support,
            long_support,
        }
    }

    #[test]
    fn candidate_path_mixed_storage_dedup_preserves_metadata_and_canonical_order() {
        let a = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 0,
            forward: false,
        };
        let large = OrientedUnitig {
            id: usize::MAX,
            forward: true,
        };
        let mut candidates = vec![
            candidate_metadata(CandidatePath::from(vec![a, b]), false, u32::MAX - 1, 1, 0),
            candidate_metadata(
                CandidatePath::Wide(vec![b.reverse(), a.reverse()]),
                true,
                8,
                2,
                3,
            ),
            candidate_metadata(CandidatePath::from(vec![large]), false, 0, 1, 2),
            candidate_metadata(CandidatePath::Wide(vec![large.reverse()]), true, 3, 2, 0),
            candidate_metadata(CandidatePath::default(), false, 1, 0, 0),
        ];
        let mut expected = candidates
            .iter()
            .map(|c| {
                (
                    canonical_path(c.path.iter().collect()),
                    c.safe,
                    c.evidence_supported,
                    c.confidence_base,
                    c.read_support,
                    c.pair_support,
                    c.long_support,
                )
            })
            .collect::<Vec<_>>();
        expected.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        let mut oracle: Vec<(Vec<OrientedUnitig>, bool, bool, f64, u32, u32, u32)> = Vec::new();
        for value in expected {
            if let Some(old) = oracle.last_mut().filter(|old| old.0 == value.0) {
                old.1 |= value.1;
                old.2 |= value.2;
                old.3 = old.3.max(value.3);
                old.4 = old.4.saturating_add(value.4);
                old.5 = old.5.saturating_add(value.5);
                old.6 = old.6.saturating_add(value.6);
            } else {
                oracle.push(value);
            }
        }
        let actual = deduplicate_path_candidates(std::mem::take(&mut candidates));
        let actual = actual
            .into_iter()
            .map(|c| {
                (
                    c.path.into_vec(),
                    c.safe,
                    c.evidence_supported,
                    c.confidence_base,
                    c.read_support,
                    c.pair_support,
                    c.long_support,
                )
            })
            .collect::<Vec<_>>();
        assert_eq!(actual, oracle);
        assert!(actual
            .iter()
            .any(|c| c.4 == u32::MAX && c.5 == 3 && c.6 == 3));
    }

    fn inference_signature(
        result: &InferenceResult,
    ) -> (
        Vec<(
            Vec<OrientedUnitig>,
            Vec<u8>,
            &'static str,
            u64,
            [u32; 4],
            [usize; 3],
            [String; 2],
        )>,
        [usize; 11],
    ) {
        let transcripts = result
            .transcripts
            .iter()
            .map(|t| {
                (
                    t.path.clone(),
                    t.sequence.clone(),
                    t.tier.as_str(),
                    t.confidence.to_bits(),
                    [
                        t.read_support,
                        t.pair_support,
                        t.long_support,
                        t.min_ambiguous_transition_support,
                    ],
                    [
                        t.ambiguous_transitions,
                        t.non_dominant_transitions,
                        t.unsupported_ambiguous_transitions,
                    ],
                    // The frozen v9 writers expose eight decimals in FASTA
                    // and ten in confidence.tsv. Independent frozen runs can
                    // differ in raw abundance bits through HashMap/EM order.
                    [
                        format!("{:.8}", t.abundance),
                        format!("{:.10}", t.abundance),
                    ],
                )
            })
            .collect();
        let s = result.stats;
        (
            transcripts,
            [
                s.safe_candidates,
                s.evidence_candidates,
                s.ambiguous_pair_candidates,
                s.coverage_flow_candidates,
                s.flow_candidates,
                s.path_candidates,
                s.deduplicated_candidates,
                s.equivalence_classes,
                s.competitively_pruned_candidates,
                s.witness_index_nodes,
                s.witness_index_bytes,
            ],
        )
    }

    #[test]
    fn minimum_length_preserves_the_pre_filter_distinct_sequence_count() {
        let graph = packing_graph_fixture();
        let run = |min_len| {
            infer(
                &graph,
                &EvidenceHypergraph::default(),
                5,
                InferOptions {
                    min_len,
                    ..InferOptions::default()
                },
            )
            .unwrap()
        };
        let all = run(0);
        let longest = all
            .transcripts
            .iter()
            .map(|t| t.sequence.len())
            .max()
            .unwrap();
        for min_len in 1..=longest + 1 {
            let filtered = run(min_len);
            assert_eq!(
                filtered.stats.deduplicated_candidates,
                all.transcripts.len()
            );
            assert!(filtered.transcripts.iter().map(|t| &t.sequence).eq(all
                .transcripts
                .iter()
                .filter(|t| t.sequence.len() >= min_len)
                .map(|t| &t.sequence)));
        }
    }

    #[test]
    fn candidate_path_serial_parallel_match_all_transcript_metadata_and_nontime_stats() {
        let graph = packing_graph_fixture();
        let mut evidence = EvidenceHypergraph::default();
        let mut paths = safe_paths(&graph);
        for id in 0..graph.store.len() {
            let start = OrientedUnitig { id, forward: true };
            for &next in graph.successors(start) {
                paths.push(vec![start, next]);
            }
        }
        for (index, path) in paths.into_iter().enumerate() {
            evidence.classes.push(EvidenceClass {
                path,
                read_support: (index % 5 + 1) as u32,
                pair_support: (index % 3) as u32,
                long_support: (index % 2) as u32,
            });
        }
        for component_flow in [false, true] {
            let options = InferOptions {
                min_len: 1,
                dominant_edge_min_support: 1,
                max_path_variants: if component_flow { 4 } else { 1 },
                component_flow,
                whole_path_witness: component_flow,
                joint_path_cover: component_flow,
                component_flow_min_coverage: 1.0,
                component_flow_max_paths: 32,
                joint_path_cover_min_unique_support: 1,
                ..InferOptions::default()
            };
            let phase = PhaseIndex::build(&evidence, component_flow);
            let nominees =
                build_evidence_candidates(&evidence.classes, &graph, &phase, options).unwrap();
            assert!(!nominees.is_empty());
            assert!(nominees
                .iter()
                .all(|c| matches!(c.path, CandidatePath::Narrow(_))));
            assert!(nominees.iter().any(|c| c.long_support > 0));
            assert!(nominees.iter().any(|c| c.pair_support > 0));
            let serial = infer(
                &graph,
                &evidence,
                5,
                InferOptions {
                    threads: 1,
                    ..options
                },
            )
            .unwrap();
            let parallel = infer(
                &graph,
                &evidence,
                5,
                InferOptions {
                    threads: 3,
                    ..options
                },
            )
            .unwrap();
            let mut abundance_bit_differences = 0;
            let mut maximum_abundance_ulp_difference = 0_u64;
            let mut maximum_abundance_absolute_difference = 0.0_f64;
            for (left, right) in serial.transcripts.iter().zip(&parallel.transcripts) {
                assert!(left.abundance.is_finite() && right.abundance.is_finite());
                let a = left.abundance.to_bits();
                let b = right.abundance.to_bits();
                abundance_bit_differences += usize::from(a != b);
                maximum_abundance_ulp_difference =
                    maximum_abundance_ulp_difference.max(a.abs_diff(b));
                maximum_abundance_absolute_difference = maximum_abundance_absolute_difference
                    .max((left.abundance - right.abundance).abs());
            }
            println!("PACKING_CONTRACT component_flow={component_flow} abundance_bit_differences={abundance_bit_differences} maximum_ulp_difference={maximum_abundance_ulp_difference} maximum_absolute_difference={maximum_abundance_absolute_difference:e} fasta_abundance_8dp_exact=true confidence_abundance_10dp_exact=true");
            // Every other metadata field and all non-time stats stay strict.
            assert_eq!(inference_signature(&serial), inference_signature(&parallel));
        }
    }

    fn frozen_path_transition_evidence(
        path: &[OrientedUnitig],
        graph: &UnitigGraph,
        phase_index: &PhaseIndex,
        min_support: u32,
        min_ratio: f64,
    ) -> PathTransitionEvidence {
        let mut result = PathTransitionEvidence::default();
        let mut observed_minimum = u32::MAX;
        for transition in 0..path.len().saturating_sub(1) {
            let outgoing = graph.successors(path[transition]);
            let incoming = graph.predecessors(path[transition + 1]);
            if outgoing.len() <= 1 && incoming.len() <= 1 {
                continue;
            }
            result.ambiguous += 1;
            let directions = [
                (outgoing.len() > 1)
                    .then(|| frozen_rank_right_transition(path, transition, outgoing, phase_index)),
                (incoming.len() > 1)
                    .then(|| frozen_rank_left_transition(path, transition, incoming, phase_index)),
            ];
            let chosen_support = directions
                .iter()
                .flatten()
                .map(|&(chosen, _)| chosen)
                .min()
                .unwrap_or(0);
            observed_minimum = observed_minimum.min(chosen_support);
            let unsupported = directions
                .iter()
                .flatten()
                .any(|&(chosen, _)| chosen < min_support);
            let non_dominant = directions.iter().flatten().any(|&(chosen, runner_up)| {
                chosen < min_support
                    || (runner_up > 0 && chosen as f64 / (runner_up as f64) < min_ratio)
            });
            result.unsupported += usize::from(unsupported);
            result.non_dominant += usize::from(non_dominant);
        }
        result.min_support = if observed_minimum == u32::MAX {
            0
        } else {
            observed_minimum
        };
        result
    }

    fn frozen_rank_right_transition(
        path: &[OrientedUnitig],
        transition: usize,
        choices: &[OrientedUnitig],
        phase_index: &PhaseIndex,
    ) -> (u32, u32) {
        let chosen = path[transition + 1];
        let prefix = &path[..=transition];
        for context_len in (1..=prefix.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
            let context = &prefix[prefix.len() - context_len..];
            let mut query = context.to_vec();
            query.push(chosen);
            let last = query.len() - 1;
            let mut chosen_support = 0;
            let mut runner_up = 0;
            for &next in choices {
                query[last] = next;
                let support = phase_index.support(&query);
                if next == chosen {
                    chosen_support = support;
                } else {
                    runner_up = runner_up.max(support);
                }
            }
            if chosen_support > 0 || runner_up > 0 {
                return (chosen_support, runner_up);
            }
        }
        (0, 0)
    }

    fn frozen_rank_left_transition(
        path: &[OrientedUnitig],
        transition: usize,
        choices: &[OrientedUnitig],
        phase_index: &PhaseIndex,
    ) -> (u32, u32) {
        let chosen = path[transition];
        let suffix = &path[transition + 1..];
        for context_len in (1..=suffix.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
            let context = &suffix[..context_len];
            let mut query = Vec::with_capacity(context.len() + 1);
            query.push(chosen);
            query.extend_from_slice(context);
            let mut chosen_support = 0;
            let mut runner_up = 0;
            for &previous in choices {
                query[0] = previous;
                let support = phase_index.support(&query);
                if previous == chosen {
                    chosen_support = support;
                } else {
                    runner_up = runner_up.max(support);
                }
            }
            if chosen_support > 0 || runner_up > 0 {
                return (chosen_support, runner_up);
            }
        }
        (0, 0)
    }

    #[derive(Default)]
    struct DenseWitnessNode {
        transitions: Vec<(OrientedUnitig, usize)>,
        failure: usize,
        depth: usize,
        support: u64,
    }

    // A bounded test oracle derives failure links from complete prefix strings,
    // independently of the production automaton's fallback-link traversal.
    struct DenseWitnessOracle {
        nodes: Vec<DenseWitnessNode>,
        prefixes: Vec<Vec<OrientedUnitig>>,
        ids: HashMap<Vec<OrientedUnitig>, usize>,
    }

    impl Default for DenseWitnessOracle {
        fn default() -> Self {
            Self {
                nodes: vec![DenseWitnessNode::default()],
                prefixes: vec![Vec::new()],
                ids: HashMap::from([(Vec::new(), 0)]),
            }
        }
    }

    impl DenseWitnessOracle {
        fn insert_path(&mut self, path: &[OrientedUnitig], weight: u32) {
            if weight == 0 {
                return;
            }
            let mut parent = 0;
            for length in 1..=path.len().min(MAX_WITNESS_CONTEXT_UNITIGS) {
                let prefix = &path[..length];
                let child = if let Some(&id) = self.ids.get(prefix) {
                    id
                } else {
                    let id = self.nodes.len();
                    self.nodes.push(DenseWitnessNode {
                        depth: length,
                        ..DenseWitnessNode::default()
                    });
                    self.nodes[parent].transitions.push((path[length - 1], id));
                    self.prefixes.push(prefix.to_vec());
                    self.ids.insert(prefix.to_vec(), id);
                    id
                };
                self.nodes[child].support =
                    self.nodes[child].support.saturating_add(u64::from(weight));
                parent = child;
            }
        }

        fn finish(&mut self) {
            for node in &mut self.nodes {
                node.transitions.sort_unstable_by_key(|entry| entry.0);
            }
            for (id, path) in self.prefixes.iter().enumerate().skip(1) {
                self.nodes[id].failure = (1..=path.len())
                    .find_map(|start| self.ids.get(&path[start..]).copied())
                    .expect("the empty suffix is the root prefix");
            }
        }

        fn assert_same(&self, index: &WitnessIndex) {
            assert_eq!(index.nodes.len(), self.nodes.len());
            for (id, (actual, expected)) in index.nodes.iter().zip(&self.nodes).enumerate() {
                assert_eq!(actual.depth, expected.depth, "state {id} depth");
                assert_eq!(actual.support, expected.support, "state {id} support");
                assert_eq!(actual.failure, expected.failure, "state {id} failure");
                assert_eq!(
                    actual.transitions.as_slice(),
                    expected.transitions.as_slice(),
                    "state {id} oriented transitions and child IDs"
                );
            }
        }

        fn extension_states(
            &self,
            path: &[OrientedUnitig],
            choices: &[OrientedUnitig],
        ) -> Vec<(OrientedUnitig, usize)> {
            let mut recent =
                path[path.len().saturating_sub(MAX_WITNESS_CONTEXT_UNITIGS - 1)..].to_vec();
            let mut states = Vec::with_capacity(choices.len());
            for &choice in choices {
                recent.push(choice);
                let state = (0..=recent.len())
                    .find_map(|start| self.ids.get(&recent[start..]).copied())
                    .unwrap();
                recent.pop();
                states.push((choice, state));
            }
            states
        }

        fn rank_extensions(
            &self,
            states: &[(OrientedUnitig, usize)],
            min_support: u32,
        ) -> Vec<(OrientedUnitig, u32)> {
            let mut ranked = Vec::new();
            let mut deepest = 2;
            for &(choice, state) in states {
                let node = &self.nodes[state];
                let support = node.support.min(u64::from(u32::MAX)) as u32;
                if support < min_support || node.depth < deepest {
                    continue;
                }
                if node.depth > deepest {
                    ranked.clear();
                    deepest = node.depth;
                }
                ranked.push((choice, support));
            }
            ranked.sort_unstable_by(|left, right| {
                right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
            });
            ranked
        }

        fn memory_bytes(&self) -> usize {
            self.nodes.capacity() * size_of::<DenseWitnessNode>()
                + self
                    .nodes
                    .iter()
                    .map(|node| node.transitions.capacity() * size_of::<(OrientedUnitig, usize)>())
                    .sum::<usize>()
        }
    }

    #[test]
    fn inline_witness_transitions_match_complete_prefix_oracle() {
        let tokens = (0..12)
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .collect::<Vec<_>>();
        let mut random = 0x7fa2_3811_48b3_921d_u64;
        let mut next = || {
            random ^= random << 13;
            random ^= random >> 7;
            random ^= random << 17;
            random
        };
        let mut paths = vec![
            Vec::new(),
            tokens.clone(),
            tokens.iter().rev().copied().collect(),
        ];
        for _ in 0..128 {
            let length = 1 + (next() % 80) as usize;
            paths.push(
                (0..length)
                    .map(|_| tokens[(next() % 24) as usize])
                    .collect(),
            );
        }
        let mut index = WitnessIndex::default();
        let mut oracle = DenseWitnessOracle::default();
        for (i, path) in paths.iter().enumerate() {
            let weight = [0, 1, 2, 7, u32::MAX][i % 5];
            for _ in 0..2 {
                index.insert_path(path, weight);
                oracle.insert_path(path, weight);
            }
        }
        index.finish();
        oracle.finish();
        oracle.assert_same(&index);
        for path in &paths {
            let mut lengths = [0, 1, 5, 63, 64, path.len()].map(|length| length.min(path.len()));
            lengths.sort_unstable();
            let mut previous = None;
            for length in lengths {
                if previous == Some(length) {
                    continue;
                }
                previous = Some(length);
                let history = &path[..length];
                let reverse = history
                    .iter()
                    .rev()
                    .map(|unitig| unitig.reverse())
                    .collect::<Vec<_>>();
                // Suffix membership is independent of the support floor. Keep
                // the complete-prefix oracle independent of production links,
                // but compute each history/choice lookup only once.
                let forward_states = oracle.extension_states(history, &tokens);
                let reverse_states = oracle.extension_states(&reverse, &tokens);
                for min_support in [0, 1, 3, u32::MAX] {
                    assert_eq!(
                        index.rank_extensions(history.iter().copied(), &tokens, min_support),
                        oracle.rank_extensions(&forward_states, min_support),
                        "forward suffix length {} and floor {min_support}",
                        history.len()
                    );
                    assert_eq!(
                        index.rank_extensions(reverse.iter().copied(), &tokens, min_support),
                        oracle.rank_extensions(&reverse_states, min_support)
                    );
                }
            }
        }
        assert!(index.build_transitions.is_empty());
        assert_eq!(index.build_transitions.capacity(), 0);
    }

    #[test]
    fn singleton_witness_states_reduce_retained_heap_without_changing_states() {
        let mut index = WitnessIndex::default();
        let mut oracle = DenseWitnessOracle::default();
        for seed in 0..128 {
            let path = (0..MAX_WITNESS_CONTEXT_UNITIGS)
                .map(|offset| OrientedUnitig {
                    id: seed * MAX_WITNESS_CONTEXT_UNITIGS + offset,
                    forward: seed % 2 == 0,
                })
                .collect::<Vec<_>>();
            index.insert_path(&path, 3);
            oracle.insert_path(&path, 3);
        }
        index.finish();
        oracle.finish();
        oracle.assert_same(&index);
        let expected = index.nodes.capacity() * size_of::<WitnessNode>()
            + index
                .nodes
                .iter()
                .map(|node| match &node.transitions {
                    WitnessTransitions::Many(edges) => {
                        edges.capacity() * size_of::<(OrientedUnitig, usize)>()
                    }
                    WitnessTransitions::Empty | WitnessTransitions::One(_) => 0,
                })
                .sum::<usize>();
        assert_eq!(index.memory_bytes(), expected);
        assert!(index.memory_bytes() < oracle.memory_bytes());
        assert_eq!(
            index
                .nodes
                .iter()
                .filter(|node| matches!(node.transitions, WitnessTransitions::One(_)))
                .count(),
            128 * (MAX_WITNESS_CONTEXT_UNITIGS - 1)
        );
    }

    #[test]
    fn linear_graph_emits_one_high_confidence_transcript() {
        let sequence = b"AACCGTTAGGCA";
        let counts = sequence
            .windows(5)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let unitigs = UnitigGraph::build(&graph).unwrap();
        let result = infer(
            &unitigs,
            &EvidenceHypergraph::default(),
            5,
            InferOptions {
                min_len: 1,
                ..InferOptions::default()
            },
        )
        .unwrap();
        assert_eq!(result.transcripts.len(), 1);
        assert_eq!(result.transcripts[0].tier, ConfidenceTier::High);
    }

    #[test]
    fn dominant_edge_requires_ratio_over_runner_up() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let c = OrientedUnitig {
            id: 2,
            forward: true,
        };
        let support = HashMap::from([((a, b), 6), ((a, c), 2)]);
        assert_eq!(choose_ranked(vec![(b, 6), (c, 2)], 2, 3.0), Some(b));
        assert_eq!(choose_ranked(vec![(b, 5), (c, 2)], 2, 3.0), None);
        assert_eq!(*support.get(&(a, b)).unwrap(), 6);
    }

    #[test]
    fn variant_search_keeps_only_alternatives_inside_the_dominance_margin() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let c = OrientedUnitig {
            id: 2,
            forward: true,
        };
        let mut ranked = vec![(a, 10), (b, 8), (c, 2)];
        retain_unresolved_alternatives(&mut ranked, 1.5);
        assert_eq!(ranked, vec![(a, 10), (b, 8)]);
    }

    #[test]
    fn whole_path_witness_overrides_a_conflicting_short_context_majority() {
        let units = (0..8)
            .map(|id| OrientedUnitig { id, forward: true })
            .collect::<Vec<_>>();
        let (a, b, c, d, e, x, z, y) = (
            units[0], units[1], units[2], units[3], units[4], units[5], units[6], units[7],
        );
        let true_path = vec![a, b, c, d, e, x];
        let conflicting_path = vec![z, b, c, d, e, y];
        let mut evidence = EvidenceHypergraph::default();
        for _ in 0..2 {
            evidence.add_read(true_path.clone());
        }
        for _ in 0..10 {
            evidence.add_read(conflicting_path.clone());
        }

        let local = PhaseIndex::build(&evidence, false);
        assert_eq!(
            choose_phased_right(&true_path[..5], &[x, y], &local, 2, 1.5),
            Some(y),
            "the bounded local context sees only the higher-coverage conflicting suffix"
        );

        let whole_path = PhaseIndex::build(&evidence, true);
        assert_eq!(
            whole_path.whole_path_right_choices(&true_path[..5], &[x, y], 2),
            vec![(x, 2)]
        );
        assert_eq!(
            choose_phased_right(&true_path[..5], &[x, y], &whole_path, 2, 1.5),
            Some(x),
            "the complete witness must preserve the upstream phase"
        );
    }

    #[test]
    fn path_transition_support_reports_the_selected_and_competing_branches() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let c = OrientedUnitig {
            id: 2,
            forward: true,
        };
        let mut support = PhaseSupport::default();
        support.add(&[a, b], 6);
        support.add(&[a, c], 2);
        let phase_index = PhaseIndex {
            support: Arc::new(support),
            witnesses: Arc::new(WitnessIndex::default()),
            origins: None,
        };
        assert_eq!(
            rank_right_transition(&[a, b], 0, &[b, c], &phase_index),
            (6, 2)
        );
    }

    #[test]
    fn path_deduplication_preserves_best_confidence_and_sums_support() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let reverse = a.reverse();
        let candidates = vec![
            Candidate {
                path: vec![a].into(),
                safe: false,
                evidence_supported: true,
                confidence_base: 2.0,
                read_support: 3,
                pair_support: 0,
                long_support: 0,
            },
            Candidate {
                path: vec![reverse].into(),
                safe: true,
                evidence_supported: false,
                confidence_base: 4.0,
                read_support: 0,
                pair_support: 2,
                long_support: 0,
            },
        ];
        let deduplicated = deduplicate_path_candidates(candidates);
        assert_eq!(deduplicated.len(), 1);
        assert_eq!(deduplicated[0].path, vec![a.min(reverse)]);
        assert!(deduplicated[0].safe);
        assert!(deduplicated[0].evidence_supported);
        assert_eq!(deduplicated[0].confidence_base, 4.0);
        assert_eq!(deduplicated[0].read_support, 3);
        assert_eq!(deduplicated[0].pair_support, 2);
    }

    #[test]
    fn coverage_fallback_requires_both_floor_and_dominance() {
        let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let mut unitigs = UnitigGraph::build(&graph).unwrap();
        let choices = (0..unitigs.store.len())
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .find_map(|unitig| {
                (unitigs.successors(unitig).len() >= 2).then(|| unitigs.successors(unitig).to_vec())
            })
            .expect("test graph should contain a branch");
        for &choice in &choices {
            unitigs.store.unitigs[choice.id].mean_coverage = 3.0;
        }
        let expected = choices[0];
        unitigs.store.unitigs[expected.id].mean_coverage = 9.0;
        assert_eq!(
            choose_coverage_dominant(&choices, &unitigs, 3.0, 3.0),
            Some(expected)
        );
        assert_eq!(
            choose_coverage_dominant(&choices, &unitigs, 10.0, 3.0),
            None
        );
        assert_eq!(choose_coverage_dominant(&choices, &unitigs, 3.0, 3.1), None);
    }

    #[test]
    fn variant_search_uses_coverage_fallback_when_phase_is_absent() {
        let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let mut unitigs = UnitigGraph::build(&graph).unwrap();
        let branch = (0..unitigs.store.len())
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .find(|&unitig| unitigs.successors(unitig).len() >= 2)
            .expect("test graph should contain a branch");
        let choices = unitigs.successors(branch).to_vec();
        for &choice in &choices {
            unitigs.store.unitigs[choice.id].mean_coverage = 3.0;
        }
        let expected = choices[0];
        unitigs.store.unitigs[expected.id].mean_coverage = 9.0;
        let phase_index = PhaseIndex {
            support: Arc::new(PhaseSupport::default()),
            witnesses: Arc::new(WitnessIndex::default()),
            origins: None,
        };
        let paths = extend_path_variants(
            vec![branch],
            &unitigs,
            &phase_index,
            2,
            1.5,
            3.0,
            3.0,
            64,
            4,
        );
        assert!(paths.iter().any(|path| {
            path.windows(2)
                .any(|transition| transition == [branch, expected])
        }));
    }

    #[test]
    fn parallel_candidate_extension_matches_serial_output() {
        let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let mut evidence = EvidenceHypergraph::default();
        for id in 0..graph.store.len() {
            evidence.add_read(vec![OrientedUnitig { id, forward: true }]);
        }
        let serial = infer(
            &graph,
            &evidence,
            5,
            InferOptions {
                threads: 1,
                min_len: 1,
                ..InferOptions::default()
            },
        )
        .unwrap();
        let parallel = infer(
            &graph,
            &evidence,
            5,
            InferOptions {
                threads: 3,
                min_len: 1,
                ..InferOptions::default()
            },
        )
        .unwrap();
        let serial_sequences = serial
            .transcripts
            .iter()
            .map(|transcript| transcript.sequence.clone())
            .collect::<Vec<_>>();
        let parallel_sequences = parallel
            .transcripts
            .iter()
            .map(|transcript| transcript.sequence.clone())
            .collect::<Vec<_>>();
        assert_eq!(serial_sequences, parallel_sequences);
        assert_eq!(serial.stats.path_candidates, parallel.stats.path_candidates);
        assert_eq!(
            serial.stats.deduplicated_candidates,
            parallel.stats.deduplicated_candidates
        );
    }

    #[test]
    fn component_flow_selects_a_sparse_nonempty_branch_path_set() {
        let sequences: [&[u8]; 3] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA", b"AAACCCGGGTAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let mut evidence = EvidenceHypergraph::default();
        for id in 0..graph.store.len() {
            let unitig = OrientedUnitig { id, forward: true };
            evidence.add_read(vec![unitig]);
            evidence.add_read(vec![unitig]);
        }
        let baseline = infer(
            &graph,
            &evidence,
            5,
            InferOptions {
                threads: 2,
                min_len: 1,
                dominant_edge_min_support: 1,
                max_path_variants: 1,
                ..InferOptions::default()
            },
        )
        .unwrap();
        let result = infer(
            &graph,
            &evidence,
            5,
            InferOptions {
                threads: 2,
                min_len: 1,
                dominant_edge_min_support: 1,
                max_path_variants: 4,
                component_flow: true,
                component_flow_min_coverage: 1.0,
                component_flow_max_paths: 4,
                ..InferOptions::default()
            },
        )
        .unwrap();
        assert!(result.stats.evidence_candidates > 0);
        assert!(result.stats.flow_candidates > 0);
        assert!(result.stats.flow_candidates <= result.stats.evidence_candidates);
        assert!(!result.transcripts.is_empty());
        let baseline_sequences = baseline
            .transcripts
            .iter()
            .map(|transcript| transcript.sequence.as_slice())
            .collect::<HashSet<_>>();
        let flow_sequences = result
            .transcripts
            .iter()
            .map(|transcript| transcript.sequence.as_slice())
            .collect::<HashSet<_>>();
        assert!(baseline_sequences.is_subset(&flow_sequences));

        let witness_result = infer(
            &graph,
            &evidence,
            5,
            InferOptions {
                threads: 2,
                min_len: 1,
                dominant_edge_min_support: 1,
                max_path_variants: 4,
                whole_path_witness: true,
                component_flow: true,
                component_flow_min_coverage: 1.0,
                component_flow_max_paths: 4,
                ..InferOptions::default()
            },
        )
        .unwrap();
        let witness_sequences = witness_result
            .transcripts
            .iter()
            .map(|transcript| transcript.sequence.as_slice())
            .collect::<HashSet<_>>();
        assert!(baseline_sequences.is_subset(&witness_sequences));
    }

    #[test]
    fn joint_path_cover_charges_branch_specific_fragment_evidence_once() {
        let unitig = |id| OrientedUnitig { id, forward: true };
        let (a, b, c, d) = (unitig(0), unitig(1), unitig(2), unitig(3));
        let candidate = |path: Vec<OrientedUnitig>| Candidate {
            path: path.into(),
            safe: false,
            evidence_supported: true,
            confidence_base: 1.0,
            read_support: 0,
            pair_support: 0,
            long_support: 0,
        };
        let baseline = vec![candidate(vec![a, b])];
        let alternatives = vec![
            candidate(vec![a, b, c]),
            candidate(vec![a, b, c]),
            candidate(vec![a, b, d]),
        ];
        let mut evidence = EvidenceHypergraph::default();
        evidence.classes = vec![
            EvidenceClass {
                path: vec![a, b],
                read_support: 100,
                ..EvidenceClass::default()
            },
            EvidenceClass {
                path: vec![b, c],
                read_support: 3,
                ..EvidenceClass::default()
            },
            EvidenceClass {
                path: vec![b, d],
                read_support: 2,
                ..EvidenceClass::default()
            },
        ];
        let selected = select_joint_path_cover_alternatives(
            &baseline,
            alternatives,
            &evidence,
            &[0, 0, 0, 0],
            2,
            8,
        );
        assert_eq!(selected.len(), 2);
        assert!(selected.iter().any(|value| value.path.ends_with(&[c])));
        assert!(selected.iter().any(|value| value.path.ends_with(&[d])));
    }

    #[test]
    fn coverage_flow_emits_graph_valid_paths_from_oriented_sources() {
        let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let candidates = build_coverage_flow_candidates(
            &graph,
            &PhaseIndex {
                support: Arc::new(PhaseSupport::default()),
                witnesses: Arc::new(WitnessIndex::default()),
                origins: None,
            },
            5,
            InferOptions {
                min_len: 1,
                component_flow: true,
                component_flow_min_coverage: 1.0,
                component_flow_max_paths: 8,
                ..InferOptions::default()
            },
        );
        assert!(!candidates.is_empty());
        for candidate in candidates {
            assert!(candidate
                .path
                .into_vec()
                .windows(2)
                .all(|edge| graph.successors(edge[0]).contains(&edge[1])));
        }
    }

    #[test]
    fn bounded_pair_bridge_search_reaches_a_direct_target() {
        let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
        let mut counts = Vec::new();
        for sequence in sequences {
            counts.extend(sequence.windows(5).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let (start, target) = (0..graph.store.len())
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .find_map(|start| {
                graph
                    .successors(start)
                    .first()
                    .map(|&target| (start, target))
            })
            .expect("test graph should contain an oriented edge");
        let paths = enumerate_supported_pair_bridges(
            start,
            target,
            &graph,
            &PhaseIndex {
                support: Arc::new(PhaseSupport::default()),
                witnesses: Arc::new(WitnessIndex::default()),
                origins: None,
            },
            5,
            4,
            100,
            2,
        );
        assert_eq!(paths, vec![vec![start, target]]);
    }

    #[test]
    fn abundance_compatibility_uses_unitig_postings_without_changing_matches() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let c = OrientedUnitig {
            id: 2,
            forward: true,
        };
        let mut evidence = EvidenceHypergraph::default();
        evidence.add_read(vec![a, b]);
        evidence.add_read(vec![a, b]);
        let mut transcripts = [test_transcript(vec![a, b]), test_transcript(vec![a, c])];
        assert_eq!(fit_abundances(&mut transcripts, &evidence, 10), 1);
        assert!(transcripts[0].abundance > 0.99);
        assert!(transcripts[1].abundance < 0.01);
    }

    #[test]
    fn zero_abundance_and_unmatched_classes_do_not_shift_later_members() {
        let unitig = |id| OrientedUnitig { id, forward: true };
        let mut evidence = EvidenceHypergraph::default();
        for (id, read_support) in [(0, 0), (3, 5), (1, 1), (2, 3)] {
            evidence.classes.push(EvidenceClass {
                path: vec![unitig(id)],
                read_support,
                ..Default::default()
            });
        }
        let mut transcripts = [0, 1, 2].map(|id| test_transcript(vec![unitig(id)]));
        assert_eq!(fit_abundances(&mut transcripts, &evidence, 3), 3);
        assert_eq!(transcripts.map(|t| t.abundance), [0.0, 0.25, 0.75]);
    }

    #[test]
    fn a_repeated_unitig_does_not_give_a_transcript_extra_abundance() {
        let a = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let mut evidence = EvidenceHypergraph::default();
        evidence.add_read(vec![a]);
        let mut transcripts = [
            test_transcript(vec![a, b, a.reverse()]),
            test_transcript(vec![a]),
        ];
        assert_eq!(fit_abundances(&mut transcripts, &evidence, 10), 1);
        assert_eq!(transcripts[0].abundance, 0.5);
        assert_eq!(transcripts[1].abundance, 0.5);
    }

    #[test]
    fn competitive_pruning_preserves_high_tier_and_drops_unexplained_discovery() {
        let mut high = test_transcript(Vec::new());
        high.tier = ConfidenceTier::High;
        let mut explained = test_transcript(Vec::new());
        explained.abundance = 1e-6;
        let unexplained = test_transcript(Vec::new());
        let mut transcripts = vec![high, explained, unexplained];
        assert_eq!(prune_competitively_unexplained(&mut transcripts, 1e-10), 1);
        assert_eq!(transcripts.len(), 2);
        assert!(transcripts
            .iter()
            .any(|transcript| transcript.tier == ConfidenceTier::High));
    }

    fn test_transcript(path: Vec<OrientedUnitig>) -> Transcript {
        Transcript {
            path,
            sequence: Vec::new(),
            tier: ConfidenceTier::Discovery,
            confidence: 0.5,
            read_support: 0,
            pair_support: 0,
            long_support: 0,
            ambiguous_transitions: 0,
            min_ambiguous_transition_support: 0,
            non_dominant_transitions: 0,
            unsupported_ambiguous_transitions: 0,
            abundance: 0.0,
        }
    }
}

#[cfg(test)]
mod contains_path_tests;
