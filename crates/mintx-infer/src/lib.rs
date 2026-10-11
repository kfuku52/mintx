use std::cmp::Ordering;
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, HashSet, VecDeque};
use std::fmt;
use std::hash::{Hash, Hasher};
use std::iter::FusedIterator;
use std::sync::Arc;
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
    let phase_index_started = Instant::now();
    let enable_whole_path =
        options.whole_path_witness && options.component_flow && options.max_path_variants > 1;
    let mut phase_index = PhaseIndex::build(evidence, enable_whole_path);
    let local_phase_index = phase_index.without_witnesses();
    let witness_index_nodes = phase_index.witnesses.nodes.len();
    let witness_index_bytes = phase_index.witnesses.memory_bytes();
    let phase_index_ms = phase_index_started.elapsed().as_millis();
    let path_extension_started = Instant::now();
    let mut candidates = Vec::<Candidate>::new();
    for path in safe_paths(graph) {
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
    let evidence_candidates = evidence_pool.len();
    // Whole-path witnesses are used only while generating nominations. The
    // conservative baseline and transition-risk calculations use short support.
    phase_index.witnesses = WitnessIndex::default();
    let evidence_pool = if options.component_flow && options.max_path_variants > 1 {
        let mut baseline_options = options;
        baseline_options.max_path_variants = 1;
        baseline_options.component_flow = false;
        let baseline = deduplicate_path_candidates(build_evidence_candidates(
            &evidence.classes,
            graph,
            &local_phase_index,
            baseline_options,
        )?);
        select_component_flow_alternatives(
            baseline,
            evidence_pool,
            evidence,
            graph,
            &phase_index,
            k,
            options,
        )
    } else {
        evidence_pool
    };
    let flow_candidates = evidence_pool.len();
    candidates.extend(evidence_pool);
    let path_extension_ms = path_extension_started.elapsed().as_millis();
    let path_dedup_started = Instant::now();
    let candidates = deduplicate_path_candidates(candidates);
    let path_candidates = candidates.len();
    let path_dedup_ms = path_dedup_started.elapsed().as_millis();

    let materialization_started = Instant::now();
    let mut by_sequence = HashMap::<Vec<u8>, Transcript>::new();
    for candidate in candidates {
        if candidate.path.is_empty() {
            continue;
        }
        let path = candidate.path.into_vec();
        let sequence = graph.materialize_path(&path, k)?;
        let reverse = reverse_complement_sequence(&sequence);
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
            sequence: sequence.clone(),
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
    let deduplicated_candidates = by_sequence.len();
    let mut transcripts = by_sequence
        .into_values()
        .filter(|transcript| transcript.sequence.len() >= options.min_len)
        .collect::<Vec<_>>();
    // Materialized transcripts own their paths; EM reads only evidence classes.
    // Release both owners of the shared short-support map before fitting.
    drop(local_phase_index);
    drop(phase_index);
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

    fn reverse_complement(&self) -> Self {
        match self {
            Self::Narrow(path) => {
                let mut reverse = Vec::with_capacity(path.len());
                reverse.extend(path.iter().rev().map(|word| word ^ 1));
                Self::Narrow(reverse)
            }
            Self::Wide(path) => {
                Self::Wide(path.iter().rev().map(|unitig| unitig.reverse()).collect())
            }
        }
    }

    fn canonical(self) -> Self {
        let reverse = self.reverse_complement();
        match reverse.cmp(&self) {
            Ordering::Less => reverse,
            _ => self,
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
        let mut query = path[path.len() - context_len..].to_vec();
        query.push(next);
        let support = phase_index.support(&query);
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
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Vec<Candidate> {
    let candidates = deduplicate_path_candidates(candidates);
    if candidates.is_empty() {
        return candidates;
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
        let span = candidate.path.span(graph, k);
        let support = candidate.read_support as u64
            + 2 * candidate.pair_support as u64
            + 4 * candidate.long_support as u64;
        let bottleneck = candidate
            .path
            .iter()
            .map(|unitig| graph.store.unitigs[unitig.id].mean_coverage)
            .fold(f32::INFINITY, f32::min)
            .max(0.0) as f64;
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
        let budget = options.component_flow_max_paths.max(1);
        let mut component_selected = 0_usize;
        for (candidate, _) in group {
            if component_selected >= budget {
                break;
            }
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
            let bottleneck = candidate
                .path
                .iter()
                .map(|unitig| graph.store.unitigs[unitig.id].mean_coverage)
                .fold(f32::INFINITY, f32::min);
            if !bottleneck.is_finite() || bottleneck < options.component_flow_min_coverage {
                continue;
            }
            let explained_bases = candidate.path.span(graph, k);
            if explained_bases < options.min_len {
                continue;
            }
            selected.push(candidate);
            component_selected += 1;
        }
    }
    selected
}

/// Preserve every candidate produced by the conservative single-path walk, then use
/// a component-bounded evidence-risk gate only to admit genuinely new branch alternatives.
/// Applying residual unitig flow to the whole pool can discard a valid dominant isoform
/// merely because a shared exon was already charged to another path.
fn select_component_flow_alternatives(
    mut baseline: Vec<Candidate>,
    expanded: Vec<Candidate>,
    evidence: &EvidenceHypergraph,
    graph: &UnitigGraph,
    phase_index: &PhaseIndex,
    k: usize,
    options: InferOptions,
) -> Vec<Candidate> {
    let baseline_paths = baseline
        .iter()
        .map(|candidate| candidate.path.clone())
        .collect::<HashSet<_>>();
    let alternatives = deduplicate_path_candidates(expanded)
        .into_iter()
        .filter(|candidate| !baseline_paths.contains(&candidate.path))
        .collect::<Vec<_>>();
    let alternatives =
        select_component_flow_candidates(alternatives, graph, phase_index, k, options);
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
    baseline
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
    let mut deduplicated = Vec::<Candidate>::with_capacity(candidates.len());
    for candidate in candidates {
        if let Some(existing) = deduplicated
            .last_mut()
            .filter(|existing| existing.path == candidate.path)
        {
            existing.safe |= candidate.safe;
            existing.evidence_supported |= candidate.evidence_supported;
            existing.confidence_base = existing.confidence_base.max(candidate.confidence_base);
            existing.read_support = existing.read_support.saturating_add(candidate.read_support);
            existing.pair_support = existing.pair_support.saturating_add(candidate.pair_support);
            existing.long_support = existing.long_support.saturating_add(candidate.long_support);
        } else {
            deduplicated.push(candidate);
        }
    }
    deduplicated.shrink_to_fit();
    deduplicated
}

fn safe_paths(graph: &UnitigGraph) -> Vec<Vec<OrientedUnitig>> {
    let mut paths = Vec::new();
    let mut used = HashSet::new();
    let mut used_ids = vec![false; graph.store.len()];
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let start = OrientedUnitig { id, forward };
            if graph.predecessors(start).len() == 1 {
                continue;
            }
            if used.contains(&start) || used.contains(&start.reverse()) {
                continue;
            }
            let mut path = vec![start];
            used.insert(start);
            used_ids[start.id] = true;
            let mut current = start;
            while graph.successors(current).len() == 1 {
                let next = graph.successors(current)[0];
                if graph.predecessors(next).len() != 1 || path.contains(&next) {
                    break;
                }
                path.push(next);
                used.insert(next);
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
        both.truncate(max_variants);
    }
    both.into_iter().map(|value| value.path).collect()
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
            let mut ranked = if choices.len() == 1 {
                vec![(choices[0], 0)]
            } else {
                supported_right_choices(
                    &candidate.path,
                    choices,
                    phase_index,
                    min_support,
                    dominance_ratio,
                )
            };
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
            let mut ranked = if choices.len() == 1 {
                vec![(choices[0], 0)]
            } else {
                supported_left_choices(
                    &candidate.path,
                    choices,
                    phase_index,
                    min_support,
                    dominance_ratio,
                )
            };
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
    let mut whole_path = phase_index.whole_path_right_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        retain_unresolved_alternatives(&mut whole_path, dominance_ratio);
        return whole_path;
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[path.len() - context_len..];
        let mut ranked = choices
            .iter()
            .map(|&next| {
                let mut query = context.to_vec();
                query.push(next);
                (next, phase_index.support(&query))
            })
            .filter(|value| value.1 >= min_support)
            .collect::<Vec<_>>();
        if !ranked.is_empty() {
            ranked.sort_unstable_by(|left, right| {
                right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
            });
            retain_unresolved_alternatives(&mut ranked, dominance_ratio);
            return ranked;
        }
    }
    Vec::new()
}

fn supported_left_choices(
    path: &[OrientedUnitig],
    choices: &[OrientedUnitig],
    phase_index: &PhaseIndex,
    min_support: u32,
    dominance_ratio: f64,
) -> Vec<(OrientedUnitig, u32)> {
    let mut whole_path = phase_index.whole_path_left_choices(path, choices, min_support);
    if !whole_path.is_empty() {
        retain_unresolved_alternatives(&mut whole_path, dominance_ratio);
        return whole_path;
    }
    for context_len in (1..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS)).rev() {
        let context = &path[..context_len];
        let mut ranked = choices
            .iter()
            .map(|&previous| {
                let mut query = Vec::with_capacity(context.len() + 1);
                query.push(previous);
                query.extend_from_slice(context);
                (previous, phase_index.support(&query))
            })
            .filter(|value| value.1 >= min_support)
            .collect::<Vec<_>>();
        if !ranked.is_empty() {
            ranked.sort_unstable_by(|left, right| {
                right.1.cmp(&left.1).then_with(|| left.0.cmp(&right.0))
            });
            retain_unresolved_alternatives(&mut ranked, dominance_ratio);
            return ranked;
        }
    }
    Vec::new()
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
            .map(|&next| {
                let mut query = context.to_vec();
                query.push(next);
                (next, phase_index.support(&query))
            })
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
            .map(|&previous| {
                let mut query = Vec::with_capacity(context.len() + 1);
                query.push(previous);
                query.extend_from_slice(context);
                (previous, phase_index.support(&query))
            })
            .collect();
        if ranked.iter().any(|value| value.1 >= min_support) {
            return choose_ranked(ranked, min_support, min_ratio);
        }
    }
    None
}

struct PhaseIndex {
    support: Arc<HashMap<Vec<OrientedUnitig>, u32>>,
    witnesses: WitnessIndex,
}

impl PhaseIndex {
    fn build(evidence: &EvidenceHypergraph, whole_path_witness: bool) -> Self {
        let mut support = HashMap::<Vec<OrientedUnitig>, u32>::new();
        let mut witnesses = WitnessIndex::default();
        for class in &evidence.classes {
            let weight = class.total_support();
            index_phase_path(&mut support, &class.path, weight);
            if whole_path_witness && class.path.len() > MAX_PHASE_CONTEXT_UNITIGS + 1 {
                witnesses.insert_path(&class.path, weight);
            }
            let reverse = class
                .path
                .iter()
                .rev()
                .map(|unitig| unitig.reverse())
                .collect::<Vec<_>>();
            if reverse != class.path {
                index_phase_path(&mut support, &reverse, weight);
                if whole_path_witness && reverse.len() > MAX_PHASE_CONTEXT_UNITIGS + 1 {
                    witnesses.insert_path(&reverse, weight);
                }
            }
        }
        for (&(left, right), &count) in &evidence.pair_links {
            let weight = count.saturating_mul(2);
            *support.entry(vec![left, right]).or_default() += weight;
            *support
                .entry(vec![right.reverse(), left.reverse()])
                .or_default() += weight;
        }
        if whole_path_witness {
            witnesses.finish();
        }
        Self {
            support: Arc::new(support),
            witnesses,
        }
    }

    fn support(&self, query: &[OrientedUnitig]) -> u32 {
        self.support.get(query).copied().unwrap_or(0)
    }

    fn without_witnesses(&self) -> Self {
        Self {
            support: Arc::clone(&self.support),
            witnesses: WitnessIndex::default(),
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
        I: IntoIterator<Item = OrientedUnitig>,
    {
        if !self.enabled || choices.is_empty() {
            return Vec::new();
        }
        let mut recent = path.into_iter().collect::<VecDeque<_>>();
        while recent.len() > MAX_WITNESS_CONTEXT_UNITIGS.saturating_sub(1) {
            recent.pop_front();
        }
        let mut state = 0_usize;
        for unitig in recent {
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

fn index_phase_path(
    index: &mut HashMap<Vec<OrientedUnitig>, u32>,
    path: &[OrientedUnitig],
    weight: u32,
) {
    for length in 2..=path.len().min(MAX_PHASE_CONTEXT_UNITIGS + 1) {
        for window in path.windows(length) {
            *index.entry(window.to_vec()).or_default() += weight;
        }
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
        let mut query = (prefix_len - context_len..prefix_len)
            .map(|index| path.unitig_at(index))
            .collect::<Vec<_>>();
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
        let mut query = Vec::with_capacity(context_len + 1);
        query.push(chosen);
        query.extend((suffix_start..suffix_start + context_len).map(|index| path.unitig_at(index)));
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
        let mut ids = transcript
            .path
            .iter()
            .map(|unitig| unitig.id)
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            by_unitig[id].push(transcript_index);
        }
    }
    let classes = evidence
        .classes
        .iter()
        .filter_map(|class| {
            // Containment requires every evidence unitig to occur in the
            // transcript. Start from the rarest unitig's posting list rather
            // than scanning every transcript for every evidence class.
            let candidates = class
                .path
                .iter()
                .filter_map(|unitig| by_unitig.get(unitig.id))
                .min_by_key(|indices| indices.len())?;
            let compatible = candidates
                .iter()
                .copied()
                .filter(|&index| contains_path(&transcripts[index].path, &class.path))
                .collect::<Vec<_>>();
            (!compatible.is_empty()).then(|| (compatible, class.total_support() as f64))
        })
        .collect::<Vec<_>>();
    let mut abundance = vec![1.0 / transcripts.len() as f64; transcripts.len()];
    for _ in 0..iterations {
        let mut next = vec![0.0; transcripts.len()];
        for (compatible, count) in &classes {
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
        abundance = next;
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

fn contains_path(container: &[OrientedUnitig], needle: &[OrientedUnitig]) -> bool {
    if needle.is_empty() || needle.len() > container.len() {
        return false;
    }
    if container
        .windows(needle.len())
        .any(|window| window == needle)
    {
        return true;
    }
    let reverse = needle
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect::<Vec<_>>();
    container
        .windows(reverse.len())
        .any(|window| window == reverse)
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
                assert_eq!(path.reverse_complement().into_vec(), expected_reverse);
                assert_eq!(path.reverse_complement().reverse_complement(), path);
                assert_eq!(
                    path.clone().canonical().into_vec(),
                    canonical_path(original.clone())
                );
                for needle in &needles {
                    assert_eq!(
                        path.contains_path(needle),
                        contains_path(&original, needle),
                        "container {original:?}, query {needle:?}"
                    );
                }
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
            let phase = PhaseIndex {
                support: Arc::new(support),
                witnesses: WitnessIndex::default(),
            };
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
        let phase_index = PhaseIndex {
            support: Arc::new(HashMap::from([(vec![a, b], 6), (vec![a, c], 2)])),
            witnesses: WitnessIndex::default(),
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
            support: Arc::new(HashMap::new()),
            witnesses: WitnessIndex::default(),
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
                support: Arc::new(HashMap::new()),
                witnesses: WitnessIndex::default(),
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
                support: Arc::new(HashMap::new()),
                witnesses: WitnessIndex::default(),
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
