//! Reference-free expressed contexts. A key is the two flanks alone.
#[path = "nearby.rs"]
mod nearby;

use super::{
    metrics::{percentile, Metrics, Support},
    spectrum::Spectrum,
    ProfileArgs, Subsample,
};
use mintx_io::reads::Fragment;
use mintx_kmer::{bit_mask, for_each_canonical_kmer, reverse_complement_bits};
use serde::Serialize;
use serde_json::{json, Value};

pub(crate) const FLANK: usize = 12;
const PHASE_WIDTH: usize = 31;
pub(super) const MIN_DEPTH: usize = 8;
pub(super) const MIN_SUPPORT: usize = 3;
const FRACTION_DENOM: usize = 20;
pub(super) const MIN_FRACTION: f64 = 1. / FRACTION_DENOM as f64;
const REPEATED: u64 = u64::MAX; // The widest interior uses only 62 bits.
const ALTERNATING: u64 = 0x5555_5555_5555_5555;

// Strand is determined entirely outside the polymorphic interior.
pub(crate) fn canonical_flanks(flanks: u128) -> Option<(u64, bool)> {
    let rc = reverse_complement_bits(flanks, 2 * FLANK);
    let key = flanks.min(rc) as u64;
    let changes = key ^ (key >> 2);
    let transitions = (changes | (changes >> 1)) & ALTERNATING & bit_mask(2 * FLANK - 1) as u64;
    (flanks != rc && transitions.count_ones() >= 6).then_some((key, rc < flanks))
}

struct Hit {
    key: u64,
    interior: u64,
    second: bool,
    forward: bool,
}

struct Allele {
    word: u64,
    count: usize,
    first_copies: usize,
}

// Count variable positions within the selected alleles only. A second
// SNP found exclusively on duplicate copies cannot corroborate a mixture.
fn linked_changes<'a>(mut words: impl Iterator<Item = &'a Allele>) -> bool {
    let Some(first) = words.next() else {
        return false;
    };
    let differences = words.fold(0, |d, allele| d | (first.word ^ allele.word));
    ((differences | (differences >> 1)) & ALTERNATING).count_ones() >= 2
}

pub(super) struct Windows {
    width: usize,
    hits: Vec<Hit>,
    sample: Subsample<u64>,
    compared: usize,
    discordant: usize,
}

#[derive(Default, Serialize)]
struct Evidence {
    interior_bases: usize,
    max_observations: usize,
    hash_bits: u32,
    retained_observations: usize,
    contexts: usize,
    repeated: usize,
    below_depth: usize,
    rejected_after_support_filter: usize,
    callable: usize,
    supported_observations: usize,
    depth_qualified_observations: usize,
    singleton_disagreements: usize,
    #[serde(skip)]
    depths: Vec<usize>,
}

impl Windows {
    pub fn sites() -> Self {
        Self::new(1, 1 << 20)
    }

    pub fn phase() -> Self {
        Self::new(PHASE_WIDTH, 1 << 18)
    }

    fn new(width: usize, capacity: usize) -> Self {
        Self {
            width,
            hits: Vec::new(),
            sample: Subsample::new(capacity),
            compared: 0,
            discordant: 0,
        }
    }

    pub fn observe(&mut self, f: &Fragment, first_copy: bool) {
        self.hits.clear();
        let width = self.width;
        let flank_mask = bit_mask(FLANK);
        let interior_mask = bit_mask(width);
        for (mate, r) in std::iter::once(&f.left).chain(&f.right).enumerate() {
            for_each_canonical_kmer(&r.seq, 2 * FLANK + width, |_, word| {
                // Re-orient the masked word. A central allele must never
                // decide the key's strand, even when the outer bases tie.
                let left = word.bits >> (2 * (width + FLANK));
                let right = word.bits & flank_mask;
                let flanks = (left << (2 * FLANK)) | right;
                let Some((key, flip)) = canonical_flanks(flanks) else {
                    return;
                };
                if width > 1 && !self.sample.keeps(key) {
                    return;
                }
                let mut interior = (word.bits >> (2 * FLANK)) & interior_mask;
                if flip {
                    interior = reverse_complement_bits(interior, width);
                }
                self.hits.push(Hit {
                    key,
                    interior: interior as u64,
                    second: mate == 1,
                    forward: word.forward ^ flip,
                });
            });
        }
        self.hits.sort_unstable_by_key(|h| h.key);
        for group in self.hits.chunk_by(|a, b| a.key == b.key) {
            let allele = match group {
                [a] => a.interior,
                [a, b] if a.second != b.second && a.forward != b.forward => {
                    // Count all comparable site centers before hash thinning.
                    self.compared += 1;
                    if a.interior != b.interior {
                        self.discordant += 1;
                        continue;
                    }
                    a.interior
                }
                // A repeated flank within one read or inconsistent geometry
                // invalidates this key across the entire sampled prefix.
                _ => REPEATED,
            };
            // The low bit records duplicate sensitivity without keeping
            // per-site fragment IDs. Never discard votes on this basis.
            let vote = if allele == REPEATED {
                REPEATED
            } else {
                (allele << 1) | u64::from(!first_copy)
            };
            self.sample.push(group[0].key, vote);
        }
    }

    fn tally(mut self, mut visit: impl FnMut(usize, &[Allele], f64, usize)) -> Evidence {
        let mut e = Evidence {
            interior_bases: self.width,
            max_observations: self.sample.capacity,
            hash_bits: self.sample.bits,
            retained_observations: self.sample.entries.len(),
            ..Default::default()
        };
        // Stable key order also fixes the order of floating point sums.
        self.sample.entries.sort_unstable();
        let mut supported = Vec::new();
        for group in self.sample.entries.chunk_by(|a, b| a.0 == b.0) {
            e.contexts += 1;
            let depth = group.len();
            if group[depth - 1].1 == REPEATED {
                e.repeated += 1;
                continue;
            }
            if e.depths.len() <= depth {
                e.depths.resize(depth + 1, 0);
            }
            e.depths[depth] += 1;
            if depth < MIN_DEPTH {
                e.below_depth += 1;
                continue;
            }
            e.depth_qualified_observations += depth;
            let (mut kept, mut largest, mut matching) = (0, 0, 0.);
            supported.clear();
            for observations in group.chunk_by(|a, b| a.1 >> 1 == b.1 >> 1) {
                let count = observations.len();
                largest = largest.max(count);
                matching += count as f64 * (count - 1) as f64;
                if count >= MIN_SUPPORT && count * FRACTION_DENOM >= depth {
                    supported.push(Allele {
                        word: observations[0].1 >> 1,
                        count,
                        first_copies: observations.partition_point(|v| v.1 & 1 == 0),
                    });
                    kept += count;
                }
            }
            e.singleton_disagreements += usize::from(largest == depth - 1);
            if kept < MIN_DEPTH || depth - kept > (depth / 10).max(1) {
                e.rejected_after_support_filter += 1;
                continue;
            }
            e.callable += 1;
            e.supported_observations += kept;
            let raw_pi = 1. - matching / (depth as f64 * (depth - 1) as f64);
            visit(
                kept,
                &supported,
                raw_pi,
                MIN_SUPPORT.max(depth.div_ceil(FRACTION_DENOM)),
            );
        }
        e
    }

    pub fn summarize_sites(
        self,
        metrics: &mut Metrics,
        args: &ProfileArgs,
        fit: &mut Spectrum,
    ) -> Value {
        let overlap = Support {
            scope: "opposite_mates_matching_both_flanks",
            n: self.compared,
            unit: "comparable_centers",
            empty: "no_comparable_mate_centers",
        };
        metrics.insert(
            "mate_center_disagreement",
            overlap.fraction(self.discordant),
        );
        metrics.insert(
            "mate_error_proxy",
            overlap.mean(0.5 * self.discordant as f64, "errors_per_base"),
        );
        let mut callable_depths = Vec::new();
        let mut maf = Vec::new();
        let mut spectrum = [[0usize; 10]; 3];
        let mut by_depth = [0usize; 3];
        let mut pi_by_depth = [0.; 3];
        let mut diverse_templates = 0;
        let mut examples = Vec::new();
        let (mut multi, mut pi, mut before_filter, mut imbalance) = (0, 0., 0., 0.);
        let e = self.tally(|n, alleles, raw_pi, cutoff| {
            callable_depths.push(n as f64);
            let row = match n {
                0..20 => 0,
                20..50 => 1,
                _ => 2,
            };
            by_depth[row] += 1;
            before_filter += raw_pi;
            // Equal weight per callable context, including every monomorphic
            // context. Count mismatches between distinct fragment observations.
            let unequal: f64 = alleles
                .iter()
                .map(|a| a.count as f64 * (n - a.count) as f64)
                .sum();
            let difference = unequal / (n as f64 * (n - 1) as f64);
            pi += difference;
            pi_by_depth[row] += difference;
            match alleles {
                [_] => {}
                [a, b] => {
                    let multiple = a.first_copies.min(b.first_copies) >= 2;
                    diverse_templates += usize::from(multiple);
                    let minor = a.count.min(b.count);
                    fit.biallelic(n, minor, cutoff, multiple);
                    let frequency = minor as f64 / n as f64;
                    maf.push(frequency);
                    imbalance += 0.5 - frequency;
                    spectrum[row][(20 * minor / n).min(9)] += 1;
                    if examples.len() < 64 {
                        examples.push([minor, n]);
                    }
                }
                _ => {
                    multi += 1;
                    if alleles.iter().filter(|a| a.first_copies >= 2).count() >= 3 {
                        fit.multi += 1;
                    }
                }
            }
        });
        let sites = Support {
            scope: "expressed_short_read_contexts",
            n: e.callable,
            unit: "callable_contexts",
            empty: "no_callable_contexts",
        };
        let observed = Support {
            n: e.contexts - e.repeated,
            unit: "nonrepeated_contexts",
            empty: "no_nonrepeated_contexts",
            ..sites
        };
        metrics.insert("callable_fraction", observed.fraction(e.callable));
        callable_depths.sort_unstable_by(f64::total_cmp);
        for (name, p) in [
            ("callable_coverage_p10", 10),
            ("callable_coverage_median", 50),
            ("callable_coverage_p90", 90),
        ] {
            metrics.insert(
                name,
                sites.estimate(
                    percentile(&callable_depths, p),
                    "supported_fragments_per_context",
                ),
            );
        }
        for (name, p) in [
            ("coverage_p10", 10),
            ("coverage_median", 50),
            ("coverage_p90", 90),
        ] {
            let mut needed = (observed.n * p).div_ceil(100);
            let depth = e
                .depths
                .iter()
                .position(|&n| {
                    needed = needed.saturating_sub(n);
                    needed == 0
                })
                .unwrap_or(0);
            metrics.insert(
                name,
                observed.estimate(depth as f64, "fragments_per_context"),
            );
        }
        let qualified = Support {
            n: e.depth_qualified_observations,
            unit: "centers_at_depth_ge_8",
            empty: "no_depth_qualified_centers",
            ..sites
        };
        metrics.insert(
            "singleton_disagreement",
            qualified.fraction(e.singleton_disagreements),
        );
        metrics.insert("expressed_pi", sites.mean(pi, "differences_per_site"));
        for (i, name) in [
            "expressed_pi_depth_8_19",
            "expressed_pi_depth_20_49",
            "expressed_pi_depth_ge_50",
        ]
        .iter()
        .enumerate()
        {
            let stratum = Support {
                n: by_depth[i],
                empty: "no_callable_contexts_in_depth_band",
                ..sites
            };
            metrics.insert(name, stratum.mean(pi_by_depth[i], "differences_per_site"));
        }
        metrics.insert(
            "expressed_pi_before_support_filter",
            sites.mean(before_filter, "differences_per_site"),
        );
        metrics.insert(
            "snp_density",
            sites.mean(
                1000. * (maf.len() + multi) as f64,
                "candidate_snps_per_1000_contexts",
            ),
        );
        metrics.insert("biallelic_site_fraction", sites.fraction(maf.len()));
        let heterozygosity = match args.profile_individuals.map(|v| v.get()) {
            None => sites.missing("fraction", "unknown_number_of_individuals"),
            Some(1) if args.profile_ploidy.is_some_and(|n| n.get() == 1) => {
                sites.missing("fraction", "declared_haploid")
            }
            Some(1) => sites.fraction(maf.len()),
            Some(_) => sites.missing("fraction", "pooled_individuals"),
        };
        metrics.insert("expressed_heterozygosity_proxy", heterozygosity);
        let biallelic = Support {
            n: maf.len(),
            unit: "biallelic_contexts",
            empty: "no_supported_biallelic_sites",
            ..sites
        };
        metrics.insert(
            "biallelic_multiple_template_fraction",
            biallelic.fraction(diverse_templates),
        );
        maf.sort_unstable_by(f64::total_cmp);
        for (name, p) in [("maf_p10", 10), ("maf_median", 50), ("maf_p90", 90)] {
            metrics.insert(name, biallelic.estimate(percentile(&maf, p), "fraction"));
        }
        metrics.insert(
            "allelic_imbalance",
            biallelic.mean(imbalance, "absolute_deviation_from_half"),
        );
        let polymorphic = Support {
            n: maf.len() + multi,
            unit: "polymorphic_contexts",
            empty: "no_supported_polymorphisms",
            ..sites
        };
        metrics.insert("ploidy_multiallelic_fraction", polymorphic.fraction(multi));
        let deep = Support {
            n: spectrum[2].iter().sum(),
            unit: "biallelic_contexts_depth_ge_50",
            empty: "no_deep_biallelic_sites",
            ..sites
        };
        metrics.insert(
            "pooling_low_maf_fraction",
            deep.fraction(spectrum[2][..4].iter().sum()),
        );
        metrics.insert(
            "inferred_ploidy",
            polymorphic.missing(
                "chromosome_sets",
                "dosage_ase_paralogy_and_pooling_confounded",
            ),
        );
        metrics.insert(
            "inferred_pooling",
            polymorphic.missing("individuals", "pooling_ploidy_and_expression_confounded"),
        );
        json!({
            "windows": e, "monomorphic": e.callable - polymorphic.n,
            "biallelic": maf.len(), "multiallelic": multi,
            "depth_lower_bounds": [8, 20, 50], "callable_by_depth": by_depth,
            "maf_bin_width": 0.05, "maf_histogram_by_depth": spectrum,
            "minor_and_total_fragment_counts_first_64": examples,
        })
    }

    pub fn summarize_phase(self, metrics: &mut Metrics, fit: &mut Spectrum) -> (Value, Value) {
        let (mut informative, mut haplotypes, mut above_two) = (0, 0, 0);
        let mut nearby = nearby::Nearby::default();
        let e = self.tally(|n, words, _, _| {
            // Each complete interior was physically observed in one read.
            // One segregating position, even if triallelic, cannot show phase.
            if linked_changes(words.iter()) {
                nearby.observe(n, words);
                informative += 1;
                haplotypes += words.len();
                above_two += usize::from(words.len() > 2);
                let replicated = words.iter().filter(|a| a.first_copies >= 2);
                if replicated.clone().count() >= 3 && linked_changes(replicated) {
                    fit.excess_haplotypes += 1;
                }
            }
        });
        let linked = Support {
            scope: "physically_linked_read_interiors",
            n: informative,
            unit: "windows_with_multiple_variable_bases",
            empty: "no_multisite_phased_windows",
        };
        metrics.insert(
            "local_phased_haplotypes",
            linked.mean(haplotypes as f64, "haplotypes_per_window"),
        );
        metrics.insert("phased_more_than_two_fraction", linked.fraction(above_two));
        (
            json!({"windows": e, "informative": informative, "supported_haplotypes": haplotypes}),
            nearby.report(e.callable, metrics),
        )
    }
}
