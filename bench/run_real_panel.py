#!/usr/bin/env python3
"""Run a multi-species semi-real transcriptome benchmark panel."""

from __future__ import annotations

import argparse
import csv
import os
import shlex
import subprocess
import sys
from dataclasses import dataclass, replace
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
PREPARE_SCRIPT = SCRIPT_DIR / "prepare_real_transcriptome.py"
COMPARE_SCRIPT = SCRIPT_DIR / "compare.py"
DELTA_SCRIPT = SCRIPT_DIR / "summarize_mintx_run_deltas.py"
REPORT_SUM_GROUPS_SCRIPT = SCRIPT_DIR / "summarize_mintx_report_sum_groups.py"
COMPARE_VARIANT_DELTA_GROUPS_SCRIPT = SCRIPT_DIR / "summarize_compare_variant_delta_groups.py"
VARIANT_SUMMARY_SCRIPT = SCRIPT_DIR / "summarize_compare_variants.py"
READ_TERMINAL_GUARD_EFFECTS_SCRIPT = SCRIPT_DIR / "summarize_read_terminal_guard_effects.py"
PARTIAL_COMPLETION_PLAN_SUMMARY_SCRIPT = SCRIPT_DIR / "summarize_partial_completion_plans.py"
READ_TERMINAL_CANDIDATE_RECOMMENDATIONS_SCRIPT = (
    SCRIPT_DIR / "summarize_read_terminal_candidate_recommendations.py"
)
READ_TERMINAL_SUPPORT_REJECTED_REPLAY_RECOMMENDATIONS_SCRIPT = (
    SCRIPT_DIR / "summarize_support_rejected_replay_panel.py"
)
READ_TERMINAL_MATE_UNION_RECOMMENDATIONS_SCRIPT = (
    SCRIPT_DIR / "summarize_read_terminal_mate_union_recommendations.py"
)
READ_TERMINAL_APPLIED_REPLACEMENT_SIGNALS_SCRIPT = (
    SCRIPT_DIR / "summarize_read_terminal_applied_replacement_signals.py"
)
BOUNDARY_JOIN_CANDIDATE_SWEEPS_SCRIPT = (
    SCRIPT_DIR / "aggregate_boundary_join_candidate_sweeps.py"
)
POST_PREFIX_GRAFT_VARIANT_PLAN_SCRIPT = (
    SCRIPT_DIR / "write_post_prefix_graft_variant_plan.py"
)
SWISSPROT_REPLAY_RECOMMENDATIONS_SCRIPT = (
    SCRIPT_DIR / "summarize_swissprot_replay_recommendations.py"
)


DEFAULT_VARIANT_DELTA_KEYS = ["panel_id", "scenario", "seed", "tool", "replicate"]
DEFAULT_VARIANT_DELTA_NONNEGATIVE = [
    "full_transcript_recall",
    "mean_transcript_coverage",
    "full_transcript_kmer_recall",
    "mean_transcript_kmer_coverage",
    "kmer_recall",
    "kmer_precision",
]
DEFAULT_VARIANT_DELTA_NONINCREASING = ["uncontained_contigs", "path_chimeric_records"]
DEFAULT_VARIANT_REPORT_SUM_GROUPS = ["scenario", "species"]
PARTIAL_COMPLETION_NEXT_STAGES = [
    "boundary_join_candidate_sweeps",
    "read_terminal_candidate_recommendations",
    "read_terminal_mate_union_recommendations",
    "read_terminal_support_rejected_replay_recommendations",
]
PARTIAL_COMPLETION_NEXT_BRANCH_WORKLIST_STAGES = [
    "boundary_join_candidate_sweeps",
    "read_terminal_candidate_recommendations",
    "read_terminal_mate_union_recommendations",
]
NEXT_BRANCH_WORKLIST_STATUSES = [
    "ready",
    "calibration_ready",
    "recommendation_ready",
    "blocked_missing_branch_args",
]
DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG = (
    "--mintx-component-read-terminal-extend-preset "
    "degraded-prefix1-longest-terminal-contained-source"
)
READ_TERMINAL_PATH_RELATION_GUARDS = [
    "any",
    "non-internal-variant",
    "terminal-extension",
    "terminal-overlap",
    "terminal-extension-or-overlap",
]
READ_TERMINAL_CANDIDATE_SUMMARY_RELATION_GUARDS = [
    "auto",
    *READ_TERMINAL_PATH_RELATION_GUARDS,
]
DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD = (
    "terminal-extension-or-overlap"
)
DEFAULT_SUPPORT_REJECTED_REPLAY_STATUS = "support_rejected,novelty_rejected"
DEFAULT_SUPPORT_REJECTED_REPLAY_NOVELTY_STATUS = "local_pass,source_rejected"
DEFAULT_SUPPORT_REJECTED_REPLAY_SIDE = "prefix,suffix"
SWISSPROT_NEXT_REPLAY_AUDIT_FIELDS = [
    "source_path",
    "source_line",
    "worklist_source_path",
    "worklist_source_line",
    "worklist_group",
    "worklist_compare_variant",
    "worklist_replay_rank_profile",
    "worklist_replay_rank_priority",
    "group",
    "recommended",
    "recommendation_rank",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_score",
    "compare_variant",
    "required_report_sum",
    "replay_rank_profile",
    "replay_rank_priority",
    "filter_expression",
    "next_replay_strict_delta_out",
    "applied_variant_delta_base",
    "applied_variant_delta_new",
    "applied_variant_delta_tool",
    "applied_variant_delta_out",
    "applied_summary_filter_group_compare_variant",
    "applied_compare_variant_labels",
    "applied_compare_variant_plan_paths",
    "applied_summary_filter_group_paths",
    "next_replay_panel_args_token_count",
    "next_replay_panel_args",
]


@dataclass
class ReferenceSpec:
    label: str
    provider: str
    species: str
    division: str = "vertebrates"
    transcript_fasta: str = ""
    expression_tsv: str = ""
    expression_gct: str = ""
    expression_tissue: str = ""
    include_biotypes: tuple[str, ...] = ()
    min_transcript_len: int = 0
    max_transcripts: int = 0
    copy_group_source: str = ""


@dataclass
class Scenario:
    label: str
    positional_bias: str
    degradation_strength: float


@dataclass
class CompareVariant:
    label: str
    extra_args: tuple[str, ...] = ()


BUILTIN_PANELS = {
    "quick": [
        ReferenceSpec(
            label="ensembl-plants-arabidopsis",
            provider="ensembl",
            division="plants",
            species="arabidopsis_thaliana",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-fungi-yeast",
            provider="ensembl",
            division="fungi",
            species="saccharomyces_cerevisiae",
            include_biotypes=("protein_coding",),
        ),
    ],
    "eukaryote-core": [
        ReferenceSpec(
            label="gencode-human",
            provider="gencode",
            species="human",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="gencode-mouse",
            provider="gencode",
            species="mouse",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-plants-arabidopsis",
            provider="ensembl",
            division="plants",
            species="arabidopsis_thaliana",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-fungi-yeast",
            provider="ensembl",
            division="fungi",
            species="saccharomyces_cerevisiae",
            include_biotypes=("protein_coding",),
        ),
    ],
    "eukaryote-extended": [
        ReferenceSpec(
            label="gencode-human",
            provider="gencode",
            species="human",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="gencode-mouse",
            provider="gencode",
            species="mouse",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-plants-arabidopsis",
            provider="ensembl",
            division="plants",
            species="arabidopsis_thaliana",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-fungi-yeast",
            provider="ensembl",
            division="fungi",
            species="saccharomyces_cerevisiae",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-metazoa-drosophila",
            provider="ensembl",
            division="metazoa",
            species="drosophila_melanogaster",
            include_biotypes=("protein_coding",),
        ),
        ReferenceSpec(
            label="ensembl-protists-dictyostelium",
            provider="ensembl",
            division="protists",
            species="dictyostelium_discoideum",
            include_biotypes=("protein_coding",),
        ),
    ],
}


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Prepare GENCODE/Ensembl references, simulate degraded/fresh reads, "
            "run assembler comparisons, and aggregate a panel_summary.tsv."
        )
    )
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument(
        "--panel",
        choices=["none", *sorted(BUILTIN_PANELS)],
        default="quick",
        help="Built-in reference panel. Use 'none' with --reference-tsv for custom panels.",
    )
    parser.add_argument(
        "--reference-tsv",
        action="append",
        type=Path,
        default=[],
        help="Optional custom reference TSV. May be repeated.",
    )
    parser.add_argument(
        "--scenario",
        action="append",
        default=[],
        help="Simulation scenario as label:positional-bias:degradation-strength.",
    )
    parser.add_argument("--seeds", default="1", help="Comma-separated integer seeds.")
    parser.add_argument("--fragments", type=int, default=50_000)
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--frag-mean", type=int, default=260)
    parser.add_argument("--error-rate", type=float, default=0.003)
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument(
        "--max-transcripts",
        type=int,
        default=5000,
        help="Reference cap used when a spec does not set max_transcripts; 0 disables capping.",
    )
    parser.add_argument(
        "--min-transcript-len",
        type=int,
        default=300,
        help="Reference length filter used when a spec does not set min_transcript_len.",
    )
    parser.add_argument(
        "--include-biotype",
        action="append",
        default=[],
        help="Override reference biotype filter. May be repeated or comma-separated.",
    )
    parser.add_argument(
        "--copy-group-source",
        choices=["none", "gene"],
        default="gene",
        help="Default copy_group assignment passed to prepare_real_transcriptome.py.",
    )
    parser.add_argument(
        "--gene-expression-mode",
        choices=["split", "copy"],
        default="split",
        help="How gene-level expression is projected to transcripts.",
    )
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument(
        "--tools",
        default="mintx",
        help=(
            "Tools passed to bench/compare.py, e.g. "
            "mintx,mintx_precise,mintx_readext,mintx_adaptive,rnaspades,trinity,rnabloom."
        ),
    )
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--repeats", type=int, default=1)
    parser.add_argument("--read-remap", action="store_true")
    parser.add_argument(
        "--read-remap-method",
        choices=["bowtie2", "internal"],
        default="bowtie2",
        help="Read remapper forwarded to bench/compare.py when --read-remap is used.",
    )
    parser.add_argument(
        "--bowtie2",
        default="bowtie2",
        help="Bowtie2 executable forwarded to bench/compare.py when --read-remap is used.",
    )
    parser.add_argument(
        "--bowtie2-build",
        default="bowtie2-build",
        help="bowtie2-build executable forwarded to bench/compare.py when --read-remap is used.",
    )
    parser.add_argument("--per-transcript-details", action="store_true")
    parser.add_argument("--per-record-details", action="store_true")
    parser.add_argument(
        "--recall-failure-summary",
        nargs="?",
        const="auto",
        help="Forward recall-failure summary generation to bench/compare.py.",
    )
    parser.add_argument(
        "--recall-failure-opportunity-out",
        nargs="?",
        const="auto",
        help="Forward recall-failure partial-completion opportunity TSV generation.",
    )
    parser.add_argument(
        "--recall-failure-opportunity-plan-out",
        nargs="?",
        const="auto",
        help="Forward recall-failure aggregate partial-completion plan TSV generation.",
    )
    parser.add_argument(
        "--mintx-output",
        choices=["unitigs", "component", "paths"],
        default="component",
        help="MinTx output evaluated by compare.py.",
    )
    parser.add_argument(
        "--mintx-component-preset",
        choices=[
            "default",
            "auto-degraded",
            "large-clean",
            "large-recall",
            "large-skew",
            "large-degraded",
            "degraded-recall",
            "degraded-recall-aggressive",
            "degraded-recall-full-chase",
            "degraded-recall-full-chase-noisy",
        ],
        default="default",
        help=(
            "MinTx component preset forwarded to bench/compare.py. The default "
            "lets each direct MinTx alias choose its profile: mintx uses the "
            "recall-oriented full-chase profile and mintx_precise uses degraded-recall."
        ),
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-preset",
        choices=["none", "guarded-isolated"],
        default="none",
        help="Forward the native MinTx exact-delete prune preset through bench/compare.py.",
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-min-deleted-bases",
        type=int,
        default=0,
        help="Forward the exact-delete prune minimum deleted segment length.",
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-max-source-targets",
        type=int,
        default=0,
        help="Forward the exact-delete prune maximum targets sharing a source.",
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-max-abundance-fraction-ratio",
        type=float,
        default=0.0,
        help="Forward the exact-delete prune target/source abundance-fraction ratio cap.",
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-max-target-unique-kmers",
        type=int,
        default=0,
        help="Forward the exact-delete prune target-unique k-mer protection threshold.",
    )
    parser.add_argument(
        "--mintx-component-prune-exact-delete-soft-normal-only",
        action="store_true",
        help="Forward the exact-delete prune hard-tier protection guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-preset",
        choices=[
            "manual",
            "degraded-suffix-source",
            "degraded-prefix1-longest-source",
            "degraded-prefix1-partial-shared-source",
            "degraded-prefix1-partial-shared-contained-source",
            "degraded-prefix1-partial-shared-prefix-shared-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source-loose",
            "degraded-prefix1-longest-contained-source",
            "degraded-prefix1-longest-terminal-contained-source",
        ],
        default="manual",
        help="Forward the native MinTx read-terminal extension preset through bench/compare.py.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
        help="Forward the prefix read-terminal same-component shared-fraction increase guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
        help="Forward the suffix read-terminal same-component shared-fraction increase guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help="Forward the prefix read-terminal terminal same-component shared-fraction guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help="Forward the suffix read-terminal terminal same-component shared-fraction guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="any",
        help="Forward the read-terminal same-component max-shared path-relation guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-min-contained-records",
        type=int,
        default=0,
        help="Forward the prefix read-terminal same-component containment replacement guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-min-contained-records",
        type=int,
        default=0,
        help="Forward the suffix read-terminal same-component containment replacement guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary",
        nargs="?",
        const="auto",
        help=(
            "Forward read-terminal applied summary generation to bench/compare.py; "
            "use auto for per-run mintx.component_read_terminal_applied.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary-guard",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="terminal-extension-or-overlap",
        help="Forward the read-terminal applied guard row copied into compare summary.tsv.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary-replacement-signal",
        choices=[
            "all_final",
            "contains_same_component",
            "contained_by_same_component",
            "max_shared_ge_0_75",
            "max_shared_ge_0_90",
            "terminal_shared_ge_0_50",
            "extension_shared_ge_0_90",
            "shared_increase_gt_0",
            "low_relation_lt_0_75",
        ],
        help="Forward the applied replacement/equivalence signal row copied into summary.tsv.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary",
        nargs="?",
        const="auto",
        help=(
            "Forward read-terminal candidate summary generation to bench/compare.py; "
            "use auto for per-run mintx.component_read_terminal_candidates.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-gate-field",
        action="append",
        default=[],
        help="Forward a read-terminal candidate summary numeric gate field.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-compound-gate",
        action="append",
        default=[],
        help="Forward a read-terminal candidate summary compound gate.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
        choices=READ_TERMINAL_CANDIDATE_SUMMARY_RELATION_GUARDS,
        default="auto",
        help=(
            "Forward the path-relation guard appended to read-terminal candidate "
            "recommendation replay args; auto enables the terminal-extension-or-overlap "
            "guard for terminal-extend calibration filters and otherwise behaves like any."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay",
        nargs="?",
        const="auto",
        help=(
            "Forward guarded support-rejected read-terminal replay generation to "
            "bench/compare.py; use auto for a per-run replay FASTA"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
        action="store_true",
        help="Forward evaluation of the support-rejected replay FASTA as the mintx assembly.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-status",
        action="append",
        default=[],
        help="Forward a replay candidate status filter; may be repeated or comma-separated.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
        action="append",
        default=[],
        help=(
            "Forward a replay candidate novelty_status filter; may be repeated "
            "or comma-separated."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-side",
        action="append",
        default=[],
        help="Forward a replay candidate side filter; may be repeated or comma-separated.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-id",
        action="append",
        default=[],
        help="Forward replay candidate ids; may be repeated or comma-separated.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-tsv",
        help="Forward a replay candidate allow-list TSV.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-from-partial-targets",
        nargs="?",
        const="auto",
        help="Forward same-run partial-target candidate-filter generation.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records",
        type=int,
        default=None,
        help="Forward a replay boundary-container record floor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
        type=int,
        default=None,
        help=(
            "Forward a replay candidate maximum trimmed extension length; "
            "omit to keep bench/compare.py's default."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-source-mean-cov",
        type=float,
        default=None,
        help="Forward a replay candidate minimum source_mean_cov filter.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-max-component-introduced-novel-kmers",
        type=int,
        default=None,
        help=(
            "Forward a replay candidate maximum "
            "component_introduced_novel_kmers filter."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contains-same-component-records",
        type=int,
        default=None,
        help="Forward a replay candidate same-component contains-record filter.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contained-by-same-component-records",
        type=int,
        default=None,
        help="Forward a replay candidate contained-by-same-component filter.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-max-same-component-shared-fraction",
        type=float,
        default=None,
        help="Forward a replay candidate max same-component shared-fraction filter.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=None,
        help="Forward a replay candidate terminal same-component shared-fraction filter.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases",
        action="store_true",
        help="Forward replay acceptance of primary shorter sequence-derived added bases.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
        action="store_true",
        help="Forward replay acceptance of shorter sequence-derived added bases.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction",
        type=float,
        default=None,
        help="Forward the secondary same-component rescue max-shared floor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=None,
        help="Forward the secondary same-component rescue terminal-shared floor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov",
        type=float,
        default=None,
        help="Forward the secondary same-component rescue source coverage floor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers",
        type=int,
        default=None,
        help="Forward the secondary same-component rescue component novelty ceiling.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
        type=int,
        default=None,
        help="Forward the secondary same-component rescue novelty bypass bridge floor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases",
        type=int,
        default=None,
        help="Forward the secondary same-component rescue trimmed-extension ceiling.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation",
        action="append",
        default=[],
        help="Forward secondary same-component rescue max-shared path-relation gates.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
        action="append",
        default=[],
        help=(
            "Forward secondary same-component rescue terminal-shared "
            "path-relation gates."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-append-no-source-subsequence",
        action="store_true",
        help="Forward secondary same-component no-source-subsequence append mode.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-resolve-record-idx-by-path",
        action="store_true",
        help="Forward path-based source record_idx resolution for replay rows.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-source-extension-rows",
        action="store_true",
        help="Forward source-preserving extension-copy replay mode.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source",
        action="store_true",
        help="Forward replay acceptance of non-boundary source rows.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary",
        action="store_true",
        help="Forward replay acceptance of non-exact boundary matches.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary",
        action="store_true",
        help="Forward replay acceptance of cross-component boundary matches.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch",
        nargs="?",
        const="auto",
        help="Forward support-rejected replay exact-overlap stitching.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-as-assembly",
        action="store_true",
        help="Evaluate the support-rejected stitch FASTA as the mintx assembly.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-overlap-bases",
        type=int,
        default=8,
        help="Forward the stitch minimum exact overlap.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-overlap-bases",
        type=int,
        default=0,
        help="Forward the stitch maximum exact overlap; zero disables this ceiling.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-added-bases",
        type=int,
        default=0,
        help="Forward the stitch maximum target-only added bases.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-read-support",
        type=int,
        default=0,
        help="Forward the stitch minimum junction read support.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-anchor",
        type=int,
        default=10,
        help="Forward the stitch minimum junction read-support anchor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-junction-anchor",
        type=int,
        default=60,
        help="Forward the stitch maximum junction read-support anchor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-supported-max-anchor",
        type=int,
        default=0,
        help="Forward the stitch minimum supported max-anchor guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-support",
        type=int,
        default=0,
        help="Forward the stitch minimum oriented read-pair support.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-supported-max-anchor",
        type=int,
        default=0,
        help="Forward the stitch minimum oriented read-pair supported max-anchor guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-records",
        type=int,
        default=0,
        help="Forward the stitch minimum newly consolidated records guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-extra-records",
        type=int,
        default=0,
        help="Forward the stitch minimum extra consolidated records guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-read-pair-bridge-score",
        type=int,
        default=0,
        help="Forward the stitch consolidated read/pair bridge-score guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-candidates",
        nargs="?",
        const="auto",
        help="Forward support-rejected stitch candidate diagnostics.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-source-context",
        nargs="?",
        const="auto",
        help="Forward support-rejected stitch source-context diagnostics.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-source-extension-copy-sources",
        action="store_true",
        help="Forward support-rejected stitch source-extension-copy source mode.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-require-overlap-covers-source-extension",
        action="store_true",
        help="Forward support-rejected source-extension overlap-cover guard.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-drop-targets",
        action="store_true",
        help="Forward support-rejected stitch target-record dropping.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay",
        action="store_true",
        help="Forward native MinTx support-rejected read-terminal replay.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay-min-extension-bases",
        type=int,
        default=1,
        help="Forward native replay minimum extension bases.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay-max-extension-bases",
        type=int,
        default=60,
        help="Forward native replay maximum extension bases; 0 disables the ceiling.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary",
        nargs="?",
        const="auto",
        help=(
            "Forward read-terminal mate-union summary generation to bench/compare.py; "
            "use auto for per-run mintx.component_read_terminal_mate_union.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-alignment-mode",
        choices=["terminal", "offset", "anchor"],
        default="terminal",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-component-mate-scan",
        choices=["none", "terminal_path", "one_ended_terminal", "any_shared", "all"],
        default="none",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-mate-kind",
        action="append",
        default=[],
        choices=[
            "all",
            "source_max_shared",
            "sequence_after_max_shared",
            "sequence_after_terminal_shared",
            "extension_shared",
        ],
        help="Forward a mate kind to the read-terminal mate-union probe.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-require-path-relation",
        choices=[
            "any",
            "mate_extends_source",
            "source_extends_mate",
            "terminal_extension",
            "terminal_overlap",
            "terminal_extension_or_overlap",
            "non_internal_variant",
        ],
        default="terminal_extension_or_overlap",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-fasta-include-contained",
        action="store_true",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-evaluated",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-truth",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-anchor-score",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-coverage-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-same-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-terminal-gap-improved",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-coverage-delta-median",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-coverage-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-changed-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-truth-class-worsened",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-coverage-worsened",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-candidate-truth-uncontained",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-candidate-uncontained-novel",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep",
        nargs="?",
        const="auto",
        help=(
            "Forward boundary-join candidate abundance sweep generation to "
            "bench/compare.py; use auto for per-run "
            "mintx.component_boundary_join_candidate_sweep.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep-thresholds",
        help=(
            "comma-separated abundance_fraction thresholds forwarded to "
            "bench/compare.py for boundary-join candidate sweeps"
        ),
    )
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep-observed",
        action="store_true",
        help="include observed abundance thresholds in per-run boundary-join sweeps.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-anchor-bases",
        type=int,
        default=0,
        help="Forward the post-read-terminal prefix-graft minimum exact anchor.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-added-bases",
        type=int,
        default=80,
        help="Forward the post-read-terminal prefix-graft minimum added 5' bases.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-max-patches",
        type=int,
        default=0,
        help="Forward the post-read-terminal prefix-graft patch cap.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
        type=int,
        default=0,
        help="Forward the post-read-terminal prefix-graft source-replacement gate.",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-contained-records",
        type=int,
        default=0,
        help="Forward the post-read-terminal prefix-graft same-component containment gate.",
    )
    parser.add_argument("--mintx-counter", choices=["memory", "bucket"], default="bucket")
    parser.add_argument(
        "--compare-extra",
        action="append",
        default=[],
        help="Extra argument string appended to each bench/compare.py command.",
    )
    parser.add_argument(
        "--compare-variant",
        action="append",
        nargs=2,
        metavar=("LABEL", "EXTRA_ARGS"),
        default=[],
        help=(
            "Run an additional compare.py variant with a label and extra argument string. "
            "May be repeated; when omitted, one unlabeled default compare is run."
        ),
    )
    parser.add_argument(
        "--compare-variant-plan",
        action="append",
        type=Path,
        default=[],
        help=(
            "Replay compare variants from a TSV with compare_variant and compare_arg "
            "columns, such as summarize_read_terminal_guard_effects.py "
            "--variant-plan-out; may be repeated."
        ),
    )
    parser.add_argument(
        "--variant-summary-out",
        type=Path,
        help="After panel_summary.tsv is written, run compare-variant summary ranking here.",
    )
    parser.add_argument(
        "--variant-summary-baseline",
        default="default",
        help="baseline compare_variant label for --variant-summary-out",
    )
    parser.add_argument("--variant-summary-quality-metric", default="auto")
    parser.add_argument("--variant-summary-precision-metric", default="eval_kmer_precision")
    parser.add_argument("--variant-summary-uncontained-metric", default="eval_uncontained_contigs")
    parser.add_argument("--variant-summary-selection-metric", default="")
    parser.add_argument(
        "--variant-summary-selection-metric-direction",
        choices=["max", "min"],
        default="max",
    )
    parser.add_argument("--variant-summary-min-selection-delta", type=float, default=None)
    parser.add_argument("--variant-summary-max-quality-loss", type=float, default=0.0)
    parser.add_argument("--variant-summary-max-precision-loss", type=float, default=0.0)
    parser.add_argument("--variant-summary-max-uncontained-delta", type=float, default=0.0)
    parser.add_argument("--variant-summary-max-seconds-ratio", type=float, default=0.0)
    parser.add_argument("--variant-summary-max-rss-ratio", type=float, default=0.0)
    parser.add_argument(
        "--variant-summary-metric",
        action="append",
        default=[],
        help="additional metric forwarded to summarize_compare_variants.py; may be repeated",
    )
    parser.add_argument(
        "--variant-summary-require-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="candidate report-sum requirement forwarded to summarize_compare_variants.py",
    )
    parser.add_argument(
        "--variant-summary-variant-require-report-sum",
        action="append",
        default=[],
        metavar="VARIANT:KEY>=VALUE",
        help=(
            "variant-specific report-sum requirement forwarded to "
            "summarize_compare_variants.py"
        ),
    )
    parser.add_argument("--variant-summary-include-all-numeric", action="store_true")
    parser.add_argument("--variant-summary-allow-incomplete-variants", action="store_true")
    parser.add_argument(
        "--swissprot-replay-recommendations-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate replay-ready "
            "Swiss-Prot candidate gate recommendations here."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 Swiss-Prot replay recommendations.",
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for Swiss-Prot replay.",
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-worklist-out",
        type=Path,
        help=(
            "Optional one-row-per-group run_real_panel.py args recipe TSV for "
            "next Swiss-Prot replay runs."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args",
        action="store_true",
        help=(
            "Forward --next-replay-worklist-omit-panel-args to "
            "summarize_swissprot_replay_recommendations.py so generated "
            "next-replay worklists omit duplicated panel args."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-tool",
        default="mintx",
        help="tool row filter forwarded to summarize_swissprot_replay_recommendations.py.",
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-require-calibration-status",
        default="ok",
        help=(
            "required swissprot_candidate_calibration_status forwarded to "
            "summarize_swissprot_replay_recommendations.py; empty disables"
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when --swissprot-replay-recommendations-group-by "
            "columns."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-runs",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-input-rows",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-truth-supported-total",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-truth-supported-recall",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-truth-uncontained-dropped",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-min-truth-uncontained-drop-rate",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-baseline-variant",
        default="default",
        help=(
            "baseline compare_variant label forwarded to emitted Swiss-Prot "
            "next_replay_panel_args"
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-strict-delta-out",
        type=Path,
        help=(
            "strict-delta output path forwarded to emitted Swiss-Prot "
            "next_replay_panel_args; also overrides --variant-delta-out when "
            "reading --swissprot-replay-recommendations-next-replay-args-in"
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-args-in",
        type=Path,
        help=(
            "Read next_replay_panel_args from a previous Swiss-Prot replay "
            "recommendation TSV and apply them before planning compare variants."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-worklist-in",
        type=Path,
        help=(
            "Read a Swiss-Prot next-replay worklist row and expand its "
            "next_replay_args_in/group/rank/strict-delta/audit fields before "
            "applying next_replay_panel_args."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-group",
        default="",
        help=(
            "group value to select when "
            "--swissprot-replay-recommendations-next-replay-args-in contains "
            "multiple recommended rows."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-rank-profile",
        default="",
        help=(
            "optional replay_rank_profile value used to filter "
            "--swissprot-replay-recommendations-next-replay-args-in rows"
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-max-rank-priority",
        type=int,
        help=(
            "optional maximum numeric replay_rank_priority used to filter "
            "--swissprot-replay-recommendations-next-replay-args-in rows"
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-next-replay-audit-out",
        type=Path,
        help=(
            "Optional TSV recording the selected next_replay_panel_args row and "
            "the compare/delta arguments applied from it."
        ),
    )
    parser.add_argument(
        "--swissprot-replay-recommendations-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate recall-failure "
            "partial-completion plan sidecars here."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-per-run-out",
        type=Path,
        help="Optional normalized per-run partial-completion plan rows.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-out",
        type=Path,
        help="Optional one-row-per-group top passing partial-completion recommendations.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-worklist-out",
        type=Path,
        help=(
            "Optional compact TSV of recommended partial-completion follow-up "
            "branch calibration/replay handoffs."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-worklist-stage",
        action="append",
        choices=PARTIAL_COMPLETION_NEXT_BRANCH_WORKLIST_STAGES,
        default=[],
        help="Forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-worklist-status",
        action="append",
        choices=NEXT_BRANCH_WORKLIST_STATUSES,
        default=[],
        help="Forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-worklist-max-replay-order",
        type=float,
        help="Forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-in",
        type=Path,
        help=(
            "Existing partial-completion recommendation TSV to consume for "
            "follow-up filters; defaults to --partial-completion-plan-summary-recommendation-out."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-required-report-sum",
        choices=["none", "next"],
        default="none",
        help=(
            "forwarded to summarize_partial_completion_plans.py; 'next' copies "
            "the recommended family's follow-up activity counter into "
            "required_report_sum"
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-required-eval-sum-delta",
        action="append",
        default=[],
        help=(
            "forwarded to summarize_partial_completion_plans.py; append an extra "
            "required_eval_sum_delta to emitted recommendation rows"
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-min-full-recovery-coverage-gap-improvement",
        type=float,
        help=(
            "forwarded to summarize_partial_completion_plans.py; append a "
            "full_interval_or_truth_contained_coverage_gap improvement gate to "
            "emitted recommendation rows"
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-recommendation-split-by-next-stage",
        action="store_true",
        help=(
            "forwarded to summarize_partial_completion_plans.py; emit one "
            "recommendation per group and next_recommendation_stage"
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-min-runs",
        type=float,
        default=0.0,
        help=(
            "minimum run floor to include in next branch recommendation handoff "
            "args emitted by summarize_partial_completion_plans.py."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-min-input-rows",
        type=float,
        default=0.0,
        help=(
            "minimum input-row floor to include in next branch recommendation "
            "handoff args emitted by summarize_partial_completion_plans.py."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-branch-read-terminal-candidate-relation-guard",
        choices=READ_TERMINAL_PATH_RELATION_GUARDS,
        default=DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD,
        help=(
            "read-terminal candidate summary relation guard to include in emitted "
            "terminal-extend branch handoff args; use 'any' to suppress it."
        ),
    )
    parser.add_argument(
        "--partial-completion-plan-summary-tool",
        default="mintx",
        help="tool row filter forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-group-column",
        action="append",
        default=[],
        help="summary column used when --partial-completion-plan-summary-group-by columns.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-family",
        action="append",
        default=[],
        help="completion_family filter forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-bucket",
        action="append",
        default=[],
        help="completion_bucket filter forwarded to summarize_partial_completion_plans.py.",
    )
    parser.add_argument(
        "--partial-completion-plan-summary-next-recommendation-stage",
        action="append",
        choices=PARTIAL_COMPLETION_NEXT_STAGES,
        default=[],
        help=(
            "next_recommendation_stage filter forwarded to "
            "summarize_partial_completion_plans.py."
        ),
    )
    parser.add_argument("--partial-completion-plan-summary-fail-on-missing", action="store_true")
    parser.add_argument("--partial-completion-plan-summary-require-recommendation", action="store_true")
    parser.add_argument("--partial-completion-plan-summary-min-runs", type=float, default=0.0)
    parser.add_argument("--partial-completion-plan-summary-min-input-rows", type=float, default=0.0)
    parser.add_argument("--partial-completion-plan-summary-min-transcripts", type=float, default=0.0)
    parser.add_argument(
        "--partial-completion-plan-summary-min-high-coverage-partial-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--partial-completion-plan-summary-min-near-full-partial-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--partial-completion-plan-summary-min-full-kmer-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--post-prefix-graft-variant-plan-out",
        type=Path,
        help=(
            "After partial-completion recommendations are available, write a "
            "post-read-terminal prefix-graft compare-variant plan here."
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-variant-plan-recommendation-in",
        type=Path,
        help=(
            "Existing partial-completion recommendation TSV to feed into the "
            "post-prefix graft variant-plan writer."
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "feed --partial-completion-plan-summary-recommendation-in/out into "
            "the post-prefix graft variant-plan writer."
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-variant-plan-require-recommendation",
        action="store_true",
        help="fail the post-prefix graft plan writer unless an input recommendation passes.",
    )
    parser.add_argument(
        "--post-prefix-graft-base-compare-arg",
        default=DEFAULT_POST_PREFIX_GRAFT_BASE_COMPARE_ARG,
        help=(
            "base bench/compare.py argument string for the read-terminal variant "
            "that the post-prefix graft replay should build on"
        ),
    )
    parser.add_argument(
        "--post-prefix-graft-compare-variant",
        default="",
        help="optional compare_variant label prefix for post-prefix graft replay rows.",
    )
    parser.add_argument("--post-prefix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--post-prefix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--post-prefix-graft-max-patches", type=int, default=8)
    parser.add_argument("--post-prefix-graft-min-replaced-sources", type=int, default=2)
    parser.add_argument("--post-prefix-graft-min-contained-records", type=int, default=3)
    parser.add_argument(
        "--post-prefix-graft-required-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_report_sum value for emitted post-prefix graft plan rows.",
    )
    parser.add_argument(
        "--post-prefix-graft-no-default-required-report-sum",
        action="store_true",
        help="do not add the default post-prefix graft activity counter to plan rows.",
    )
    parser.add_argument(
        "--post-prefix-graft-required-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_eval_sum_delta value for emitted plan rows.",
    )
    parser.add_argument(
        "--post-prefix-graft-candidate-delta-gate",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help="extra candidate_delta_gate value for emitted plan rows.",
    )
    parser.add_argument(
        "--post-prefix-graft-required-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help="extra required_summary_sum_delta value for emitted plan rows.",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate read-terminal candidate "
            "gate recommendations here."
        ),
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-per-run-out",
        type=Path,
        help="Optional normalized per-run read-terminal candidate recommendation rows.",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 candidate replay recommendations.",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for recommended candidate gates.",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-tool",
        default="mintx",
        help=(
            "tool row filter forwarded to "
            "summarize_read_terminal_candidate_recommendations.py."
        ),
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when --read-terminal-candidate-recommendations-group-by "
            "columns."
        ),
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-fail-on-missing",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-runs",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-input-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-truth-supported-total",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-truth-supported-recall",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-truth-uncontained-dropped",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-min-truth-uncontained-drop-rate",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict read-terminal candidate recommendation aggregation to "
            "groups recommended by --partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate support-rejected "
            "read-terminal replay results here."
        ),
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-per-run-out",
        type=Path,
        help="Optional normalized per-run support-rejected replay rows.",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 support-rejected replay recommendations.",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for support-rejected replay.",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-tool",
        default="mintx",
        help=(
            "tool row filter forwarded to "
            "summarize_support_rejected_replay_panel.py."
        ),
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when "
            "--read-terminal-support-rejected-replay-recommendations-group-by "
            "columns."
        ),
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-fail-on-missing",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-no-variant-plan-as-assembly",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-variant-plan-compare-arg-suffix",
        action="append",
        default=[],
        help=(
            "append extra compare args only to emitted support-rejected replay "
            "variant-plan rows"
        ),
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-runs",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-input-rows",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-selected-rows",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-selected-added-bases",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-kmer-precision",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-max-uncontained-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-max-uncontained-novel-kmer-contigs",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-kmer-recall-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-mean-transcript-coverage-delta",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-kmer-improved-transcripts",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-interval-improved-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-terminal-gap-improved-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-target-interval-improved-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-target-terminal-gap-improved-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-target-recovered-converted-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-min-target-completion-bucket-resolved-transcripts",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-max-target-interval-worsened-transcripts",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-max-target-terminal-gap-worsened-transcripts",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-required-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_eval_sum_delta value for emitted replay rows.",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-candidate-delta-gate",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra candidate_delta_gate value for emitted replay rows.",
    )
    parser.add_argument(
        "--read-terminal-support-rejected-replay-recommendations-required-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help="extra required_summary_sum_delta value for emitted replay rows.",
    )
    parser.add_argument(
        "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict read-terminal candidate, applied replacement-signal, and "
            "guard-effect aggregation to terminal-extend groups recommended by "
            "--partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument(
        "--read-terminal-extend-calibration-out-prefix",
        type=Path,
        help=(
            "fill default aggregate, recommendation, and variant-plan output "
            "paths for read-terminal candidate, applied replacement-signal, "
            "and guard-effect calibration."
        ),
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate read-terminal "
            "mate-union recommendations here."
        ),
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-per-run-out",
        type=Path,
        help="Optional normalized per-run read-terminal mate-union recommendation rows.",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 mate-union recommendations.",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for recommended mate-union diagnostics.",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay",
        action="store_true",
        help="include guarded mate-union rescue replay flags in emitted compare variants.",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-select",
        choices=["one-ended-branch-risk-rescue", "all-union-candidates"],
        default="one-ended-branch-risk-rescue",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-base-assembly",
        choices=["final", "primary-output", "component-paths"],
        default="final",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-as-assembly",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-as-assembly-gate",
        choices=["materialized", "eval-safe"],
        default="materialized",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-records",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-status",
        action="append",
        default=[],
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-overlap",
        type=int,
        default=100,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
        type=float,
        default=9.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-drop-contained-output-records",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-min-candidate-contains-component-records",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-variant-plan-rescue-replay-min-candidate-contains-extra-component-records",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-tool",
        default="mintx",
        help=(
            "tool row filter forwarded to "
            "summarize_read_terminal_mate_union_recommendations.py."
        ),
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when --read-terminal-mate-union-recommendations-group-by "
            "columns."
        ),
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-fail-on-missing",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict read-terminal mate-union recommendation aggregation to "
            "groups recommended by --partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument("--read-terminal-mate-union-recommendations-min-runs", type=float, default=1.0)
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-input-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-recommended-runs",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-rejected-runs",
        type=float,
        default=0.0,
    )
    parser.add_argument("--read-terminal-mate-union-recommendations-min-rows", type=float, default=0.0)
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-truth-evaluated",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-contains-truth",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-contains-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-contains-extra-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-candidate-contains-extra-anchor-score",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-terminal-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-terminal-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-terminal-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-coverage-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-extra-one-ended-path-same-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-one-ended-branch-risk-rescue-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-one-ended-branch-risk-rescue-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-terminal-gap-improved",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-min-coverage-delta-median",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-terminal-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-terminal-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-terminal-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-coverage-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-changed-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-branch-risk-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-extra-one-ended-path-branch-risk-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-one-ended-branch-risk-rescue-truth-class-worsened",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-one-ended-branch-risk-rescue-coverage-worsened",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-one-ended-branch-risk-rescue-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-candidate-truth-uncontained",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-mate-union-recommendations-max-candidate-uncontained-novel",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate read-terminal applied "
            "replacement/equivalence signal sidecars here."
        ),
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-per-run-out",
        type=Path,
        help="Optional normalized per-run replacement signal rows.",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 replacement signal recommendations.",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for recommended replacement signals.",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-tool",
        default="mintx",
        help=(
            "tool row filter forwarded to "
            "summarize_read_terminal_applied_replacement_signals.py."
        ),
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when "
            "--read-terminal-applied-replacement-signals-group-by columns."
        ),
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-signal",
        action="append",
        default=[],
        help="replacement/equivalence signal to keep; may be repeated.",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-fail-on-missing",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict applied replacement-signal aggregation to terminal-extend "
            "groups recommended by --partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument("--read-terminal-applied-replacement-signals-min-runs", type=float, default=1.0)
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-input-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-final-step-rows",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-truth-evaluated",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-truth-contained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-contains-truth",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-truth-supported-rate",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-min-contains-truth-rate",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-max-truth-uncontained",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-max-truth-uncontained-rate",
        type=float,
    )
    parser.add_argument(
        "--read-terminal-applied-replacement-signals-max-truth-uncontained-novel",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate boundary-join "
            "candidate abundance sweeps here."
        ),
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-per-run-out",
        type=Path,
        help="Optional normalized per-run boundary-join threshold sweep rows.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-recommendation-out",
        type=Path,
        help="Optional one-row-per-group rank-1 boundary-join recommendations.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for recommended thresholds.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-base-compare-arg",
        default="",
        help=(
            "base bench/compare.py argument string forwarded to "
            "aggregate_boundary_join_candidate_sweeps.py --base-compare-arg"
        ),
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-compare-variant-prefix",
        default="bjfit",
        help="compare_variant prefix for boundary-join replay plans.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-group-by",
        choices=["all", "variant", "matrix_label", "sweep_label", "columns"],
        default="variant",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-group-column",
        action="append",
        default=[],
        help=(
            "summary column used when --boundary-join-candidate-sweeps-group-by "
            "columns."
        ),
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-threshold",
        action="append",
        default=[],
        help="threshold forwarded to aggregate_boundary_join_candidate_sweeps.py.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-thresholds",
        help="comma-separated thresholds forwarded to aggregate_boundary_join_candidate_sweeps.py.",
    )
    parser.add_argument("--boundary-join-candidate-sweeps-recommend", action="store_true")
    parser.add_argument("--boundary-join-candidate-sweeps-fail-on-missing", action="store_true")
    parser.add_argument("--boundary-join-candidate-sweeps-require-recommendation", action="store_true")
    parser.add_argument(
        "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict boundary-join candidate sweep aggregation to groups "
            "recommended by --partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-positive-recall",
        type=float,
        default=1.0,
        help="minimum retained status-positive candidate fraction for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-supported candidate fraction for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-truth-contained-recall",
        type=float,
        default=1.0,
        help="minimum retained truth-contained candidate fraction for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-records",
        type=float,
        default=0.0,
        help="minimum total boundary-join candidate records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-runs",
        type=float,
        default=1.0,
        help="minimum independent runs required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-input-rows",
        type=float,
        default=0.0,
        help="minimum aggregated threshold rows required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-truth-supported-records",
        type=float,
        default=0.0,
        help="minimum truth-supported boundary-join records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-truth-uncontained-records",
        type=float,
        default=0.0,
        help="minimum truth-uncontained boundary-join records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-consolidating-records",
        type=float,
        default=0.0,
        help="minimum same-component consolidating boundary-join records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-kept-consolidating-records",
        type=float,
        default=0.0,
        help="minimum retained same-component consolidating records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-truth-supported-consolidating-records",
        type=float,
        default=0.0,
        help="minimum truth-supported consolidating records required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-existing-container-records",
        type=float,
        default=0.0,
        help="minimum existing-container evidence rows required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-existing-container-same-component-records",
        type=float,
        default=0.0,
        help="minimum same-component existing-container evidence rows required for recommendation.",
    )
    parser.add_argument(
        "--boundary-join-candidate-sweeps-min-existing-container-exact-records",
        type=float,
        default=0.0,
        help="minimum exact existing-container rediscovery rows required for recommendation.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, aggregate read-terminal applied "
            "guard sidecars here."
        ),
    )
    parser.add_argument(
        "--read-terminal-guard-effects-per-run-out",
        type=Path,
        help="Optional normalized per-run read-terminal guard rows.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-recommendation-out",
        type=Path,
        help="Optional per-group recommended read-terminal guard rows.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-single-recommendation-out",
        type=Path,
        help="Optional one-row TSV when every group recommends the same guard.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-variant-plan-out",
        type=Path,
        help="Optional replay-ready compare-variant plan for recommended guards.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-tool",
        default="mintx",
        help="tool row filter forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-group-by",
        choices=["all", "summary_label", "columns"],
        default="all",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-group-column",
        action="append",
        default=[],
        help="summary column used when --read-terminal-guard-effects-group-by columns.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-guard",
        action="append",
        default=[],
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        help="guard to keep in read-terminal guard-effects aggregation; may be repeated.",
    )
    parser.add_argument("--read-terminal-guard-effects-recommend", action="store_true")
    parser.add_argument(
        "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict read-terminal guard-effect aggregation to terminal-extend "
            "groups recommended by --partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument(
        "--read-terminal-guard-effects-require-recommendation",
        action="store_true",
        help=(
            "fail the guard-effects post-processing stage unless every aggregate "
            "group has a recommended guard."
        ),
    )
    parser.add_argument(
        "--read-terminal-guard-effects-require-single-recommendation",
        action="store_true",
        help=(
            "fail the guard-effects post-processing stage unless every aggregate "
            "group recommends the same guard."
        ),
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-truth-supported-retention",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-truth-contained-retention",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-input-rows",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-contains-truth-retention",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-effective-reject-rows",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-truth-uncontained-reject-rows",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument(
        "--read-terminal-guard-effects-min-truth-uncontained-reject-fraction",
        type=float,
        help="recommendation threshold forwarded to summarize_read_terminal_guard_effects.py.",
    )
    parser.add_argument("--read-terminal-guard-effects-fail-on-missing", action="store_true")
    parser.add_argument(
        "--variant-delta-out",
        type=Path,
        help=(
            "After panel_summary.tsv is written, run strict baseline/candidate "
            "variant delta validation and write the TSV here."
        ),
    )
    parser.add_argument(
        "--variant-delta-base",
        default="default",
        help="baseline compare_variant label for --variant-delta-out",
    )
    parser.add_argument(
        "--variant-delta-new",
        default="",
        help="candidate compare_variant label for --variant-delta-out",
    )
    parser.add_argument(
        "--variant-delta-tool",
        default="mintx",
        help="tool row filter used for --variant-delta-out",
    )
    parser.add_argument(
        "--variant-delta-summary-key",
        action="append",
        default=[],
        help=(
            "summary key column forwarded to the delta gate; defaults to "
            "panel_id,scenario,seed,tool,replicate"
        ),
    )
    parser.add_argument(
        "--variant-delta-summary-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help=(
            "extra row filter forwarded to the variant delta gate; useful for "
            "species/scenario-specific validation and may be repeated"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-eval-nonnegative",
        action="append",
        default=[],
        help=(
            "eval metric that must not decrease in the candidate; defaults to "
            "recall/coverage/precision metrics"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-eval-nonincreasing",
        action="append",
        default=[],
        help=(
            "eval metric that must not increase in the candidate; defaults to "
            "uncontained/path-chimeric metrics"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-new-report",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="report field requirement forwarded to the candidate delta gate; may be repeated",
    )
    parser.add_argument(
        "--variant-delta-require-new-report-sum",
        action="append",
        default=[],
        metavar="KEY>=VALUE",
        help=(
            "candidate numeric report-sum requirement forwarded to the delta gate; "
            "use this to ensure a non-default gate actually fired; compare-variant "
            "plans may also provide a required_report_sum column"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-aggregate-eval-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "aggregate eval sum-delta requirement forwarded to the delta gate; "
            "for example uncontained_contigs<=-1 requires an artifact-count drop; "
            "compare-variant plans may also provide a required_eval_sum_delta column"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-aggregate-summary-sum-delta",
        action="append",
        default=[],
        metavar="KEY<=VALUE",
        help=(
            "aggregate raw summary-column sum-delta requirement forwarded to the delta gate; "
            "for example recall_failure_completion_extend_transcripts<=-1 requires "
            "a partial-completion backlog drop; compare-variant plans may also provide "
            "candidate_delta_gate or required_summary_sum_delta columns"
        ),
    )
    parser.add_argument(
        "--variant-delta-summary-filter-group-next-stage",
        choices=PARTIAL_COMPLETION_NEXT_STAGES,
        default="",
        help=(
            "forwarded to summarize_mintx_run_deltas.py "
            "--summary-filter-group-next-stage for mixed partial-recommendation TSVs"
        ),
    )
    parser.add_argument(
        "--variant-delta-summary-filter-group-compare-variant",
        default="",
        help=(
            "forwarded to summarize_mintx_run_deltas.py "
            "--summary-filter-group-compare-variant for replay-plan TSVs"
        ),
    )
    parser.add_argument(
        "--variant-delta-summary-filter-groups",
        type=Path,
        action="append",
        default=[],
        help=(
            "additional summary-filter-groups TSV forwarded directly to "
            "summarize_mintx_run_deltas.py; may be repeated"
        ),
    )
    parser.add_argument(
        "--variant-delta-report-sum-groups-out",
        type=Path,
        help=(
            "write candidate report-sum groups before the strict delta gate; "
            "uses --variant-delta-require-new-report-sum metrics"
        ),
    )
    parser.add_argument(
        "--variant-delta-report-sum-group-by",
        action="append",
        default=[],
        help="column used to group report sums; defaults to scenario,species",
    )
    parser.add_argument(
        "--variant-delta-report-sum-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="extra row filter for report-sum group discovery; may be repeated",
    )
    parser.add_argument(
        "--variant-delta-report-sum-require-passing-group",
        action="store_true",
        help=(
            "fail report-sum group discovery unless at least one group satisfies "
            "every --variant-delta-require-new-report-sum requirement"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-report-sum-passing-groups",
        action="store_true",
        help=(
            "restrict strict delta validation to groups passing "
            "--variant-delta-report-sum-groups-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-compare-groups-out",
        type=Path,
        help=(
            "write paired baseline/candidate groups that satisfy report-sum "
            "activity and aggregate eval-delta requirements before strict delta"
        ),
    )
    parser.add_argument(
        "--variant-delta-compare-group-by",
        action="append",
        default=[],
        help="column used to group paired variant deltas; defaults to scenario,species",
    )
    parser.add_argument(
        "--variant-delta-compare-group-pair-key",
        action="append",
        default=[],
        help=(
            "column used to pair baseline/candidate rows inside compare groups; "
            "defaults to the variant delta summary keys"
        ),
    )
    parser.add_argument(
        "--variant-delta-compare-group-filter",
        action="append",
        default=[],
        metavar="KEY=VALUE",
        help="extra shared row filter for paired compare-group discovery; may be repeated",
    )
    parser.add_argument(
        "--variant-delta-compare-group-require-passing-group",
        action="store_true",
        help=(
            "fail paired compare-group discovery unless at least one group "
            "satisfies every report-sum and eval-delta requirement"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-compare-passing-groups",
        action="store_true",
        help=(
            "restrict strict delta validation to groups passing "
            "--variant-delta-compare-groups-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-partial-completion-plan-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--partial-completion-plan-summary-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-partial-completion-candidate-delta-gates",
        action="store_true",
        help=(
            "when filtering to partial-completion plan recommendations, require "
            "their candidate_delta_gate backlog movements in the strict delta gate"
        ),
    )
    parser.add_argument(
        "--variant-delta-require-summary-filter-group-candidate-delta-gates",
        action="store_true",
        help=(
            "require candidate_delta_gate values carried by any "
            "--variant-delta-summary-filter-groups TSV in the strict delta gate"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-candidate-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--read-terminal-candidate-recommendations-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--boundary-join-candidate-sweeps-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-mate-union-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--read-terminal-mate-union-recommendations-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--read-terminal-applied-replacement-signals-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-guard-effects-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--read-terminal-guard-effects-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by "
            "--read-terminal-support-rejected-replay-recommendations-recommendation-out"
        ),
    )
    parser.add_argument(
        "--variant-delta-filter-to-read-terminal-extend-calibration-recommendations",
        action="store_true",
        help=(
            "restrict strict delta validation to groups recommended by the "
            "read-terminal candidate, applied replacement-signal, and guard-effect "
            "calibration recommendation outputs"
        ),
    )
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--simulate-only", action="store_true")
    parser.add_argument("--compare-only", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    apply_read_terminal_extend_calibration_out_prefix(args)
    apply_swissprot_next_replay_worklist_args(parser, args)
    apply_swissprot_next_replay_args(parser, args)
    validate_compare_variant_plan_inputs(parser, args)
    infer_variant_delta_new_from_compare_variants(args)
    validate_args(parser, args)
    outdir = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)

    references = load_references(args)
    scenarios = parse_scenarios(args.scenario)
    seeds = parse_seeds(args.seeds)
    compare_variants = parse_compare_variants(
        load_compare_variant_specs(args.compare_variant, args.compare_variant_plan)
    )
    use_labeled_compare_dirs = bool(args.compare_variant or args.compare_variant_plan)
    command_rows: list[dict[str, str]] = []
    manifest_rows: list[dict[str, str]] = []

    for spec in references:
        effective = apply_reference_defaults(spec, args)
        ref_dir = outdir / "refs" / effective.label
        prep_cmd = build_prepare_cmd(effective, ref_dir, args)
        run_stage("prepare", prep_cmd, command_rows, args, effective, "", "", ref_dir)

        for scenario in scenarios:
            for seed in seeds:
                sim_dir = outdir / "sim" / effective.label / scenario.label / f"seed{seed}"
                sim_prefix = sim_dir / "reads"
                sim_cmd = build_simulate_cmd(effective, ref_dir, sim_prefix, scenario, seed, args)
                run_stage(
                    "simulate",
                    sim_cmd,
                    command_rows,
                    args,
                    effective,
                    scenario.label,
                    str(seed),
                    sim_dir,
                )

                base_compare_dir = outdir / "compare" / effective.label / scenario.label / f"seed{seed}"
                for variant in compare_variants:
                    compare_dir = compare_dir_for(
                        base_compare_dir,
                        variant,
                        use_labeled_compare_dirs,
                    )
                    if not args.dry_run and not args.prepare_only and not args.simulate_only:
                        ensure_compare_inputs(sim_prefix)
                    compare_cmd = build_compare_cmd(sim_prefix, compare_dir, args, variant)
                    run_stage(
                        "compare",
                        compare_cmd,
                        command_rows,
                        args,
                        effective,
                        scenario.label,
                        str(seed),
                        compare_dir,
                        variant.label,
                    )

                    manifest_rows.append(
                        {
                            "panel_id": effective.label,
                            "provider": effective.provider,
                            "division": effective.division,
                            "species": effective.species,
                            "scenario": scenario.label,
                            "positional_bias": scenario.positional_bias,
                            "degradation_strength": f"{scenario.degradation_strength:.12g}",
                            "seed": str(seed),
                            "compare_variant": variant.label,
                            "reference_dir": str(ref_dir),
                            "sim_prefix": str(sim_prefix),
                            "truth": str(sim_prefix.with_name(sim_prefix.name + ".transcripts.fa")),
                            "left": str(sim_prefix.with_name(sim_prefix.name + "_1.fq")),
                            "right": str(sim_prefix.with_name(sim_prefix.name + "_2.fq")),
                            "compare_dir": str(compare_dir),
                        }
                    )

    write_tsv(outdir / "panel_manifest.tsv", manifest_rows)
    aggregate_panel_summary(outdir, manifest_rows)
    try:
        run_variant_summary(outdir, args, command_rows)
        run_variant_report_sum_groups(outdir, args, command_rows)
        run_variant_delta_compare_groups(outdir, args, command_rows)
        run_swissprot_replay_recommendations(outdir, args, command_rows)
        run_partial_completion_plan_summary(outdir, args, command_rows)
        run_post_prefix_graft_variant_plan(outdir, args, command_rows)
        run_read_terminal_candidate_recommendations(outdir, args, command_rows)
        run_read_terminal_support_rejected_replay_recommendations(
            outdir,
            args,
            command_rows,
        )
        run_read_terminal_mate_union_recommendations(outdir, args, command_rows)
        run_read_terminal_applied_replacement_signals(outdir, args, command_rows)
        run_boundary_join_candidate_sweeps(outdir, args, command_rows)
        run_read_terminal_guard_effects(outdir, args, command_rows)
        run_variant_delta_validation(outdir, args, command_rows)
    finally:
        annotate_swissprot_next_replay_command_rows(command_rows, args)
        write_tsv(outdir / "panel_commands.tsv", command_rows)
    print(outdir / "panel_summary.tsv")
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.fragments <= 0:
        parser.error("--fragments must be > 0")
    if args.read_len <= 0:
        parser.error("--read-len must be > 0")
    if args.frag_mean < args.read_len:
        parser.error("--frag-mean must be >= --read-len")
    if args.error_rate < 0 or args.error_rate > 1:
        parser.error("--error-rate must be in [0, 1]")
    if args.max_transcripts < 0:
        parser.error("--max-transcripts must be >= 0")
    if args.min_transcript_len < 0:
        parser.error("--min-transcript-len must be >= 0")
    active_modes = sum(bool(x) for x in [args.prepare_only, args.simulate_only, args.compare_only])
    if active_modes > 1:
        parser.error("use at most one of --prepare-only, --simulate-only, --compare-only")
    if args.panel == "none" and not args.reference_tsv:
        parser.error("--panel none requires at least one --reference-tsv")
    if args.variant_delta_out and not args.variant_delta_new:
        parser.error("--variant-delta-out requires --variant-delta-new")
    if args.variant_delta_summary_filter_groups and not args.variant_delta_out:
        parser.error("--variant-delta-summary-filter-groups requires --variant-delta-out")
    if (
        args.variant_delta_require_summary_filter_group_candidate_delta_gates
        and not args.variant_delta_out
    ):
        parser.error(
            "--variant-delta-require-summary-filter-group-candidate-delta-gates "
            "requires --variant-delta-out"
        )
    if (
        args.variant_summary_min_selection_delta is not None
        and not args.variant_summary_selection_metric
    ):
        parser.error(
            "--variant-summary-min-selection-delta requires "
            "--variant-summary-selection-metric"
        )
    if (
        args.partial_completion_plan_summary_recommendation_min_full_recovery_coverage_gap_improvement
        is not None
        and args.partial_completion_plan_summary_recommendation_min_full_recovery_coverage_gap_improvement < 0.0
    ):
        parser.error(
            "--partial-completion-plan-summary-recommendation-min-full-recovery-"
            "coverage-gap-improvement must be >= 0"
        )
    if args.variant_delta_report_sum_groups_out:
        if not args.variant_delta_new:
            parser.error("--variant-delta-report-sum-groups-out requires --variant-delta-new")
        if not variant_delta_required_new_report_sums(args):
            parser.error(
                "--variant-delta-report-sum-groups-out requires at least one "
                "--variant-delta-require-new-report-sum or compare-variant-plan "
                "required_report_sum"
            )
    if args.variant_delta_filter_to_report_sum_passing_groups:
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-report-sum-passing-groups requires --variant-delta-out"
            )
        if not args.variant_delta_report_sum_groups_out:
            parser.error(
                "--variant-delta-filter-to-report-sum-passing-groups requires "
                "--variant-delta-report-sum-groups-out"
            )
    if args.variant_delta_compare_groups_out:
        if not args.variant_delta_base or not args.variant_delta_new:
            parser.error(
                "--variant-delta-compare-groups-out requires "
                "--variant-delta-base and --variant-delta-new"
            )
        if (
            not variant_delta_required_new_report_sums(args)
            and not variant_delta_required_aggregate_eval_sum_deltas(args)
            and not variant_delta_required_aggregate_summary_sum_deltas(args)
        ):
            parser.error(
                "--variant-delta-compare-groups-out requires at least one "
                "--variant-delta-require-new-report-sum, compare-variant-plan "
                "required_report_sum, or "
                "--variant-delta-require-aggregate-eval-sum-delta, or "
                "--variant-delta-require-aggregate-summary-sum-delta"
            )
    if args.variant_delta_filter_to_compare_passing_groups:
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-compare-passing-groups requires "
                "--variant-delta-out"
            )
        if not args.variant_delta_compare_groups_out:
            parser.error(
                "--variant-delta-filter-to-compare-passing-groups requires "
                "--variant-delta-compare-groups-out"
            )
    if (
        args.partial_completion_plan_summary_recommendation_out
        and not args.partial_completion_plan_summary_out
    ):
        parser.error(
            "--partial-completion-plan-summary-recommendation-out requires "
            "--partial-completion-plan-summary-out"
        )
    if args.partial_completion_plan_summary_next_branch_worklist_out:
        if not args.partial_completion_plan_summary_out:
            parser.error(
                "--partial-completion-plan-summary-next-branch-worklist-out "
                "requires --partial-completion-plan-summary-out"
            )
        if not args.partial_completion_plan_summary_recommendation_out:
            parser.error(
                "--partial-completion-plan-summary-next-branch-worklist-out "
                "requires --partial-completion-plan-summary-recommendation-out"
            )
    if (
        args.partial_completion_plan_summary_next_branch_worklist_stage
        or args.partial_completion_plan_summary_next_branch_worklist_status
        or args.partial_completion_plan_summary_next_branch_worklist_max_replay_order
        is not None
    ) and not args.partial_completion_plan_summary_next_branch_worklist_out:
        parser.error(
            "--partial-completion-plan-summary-next-branch-worklist filters "
            "require --partial-completion-plan-summary-next-branch-worklist-out"
        )
    if (
        args.swissprot_replay_recommendations_recommendation_out
        and not args.swissprot_replay_recommendations_out
    ):
        parser.error(
            "--swissprot-replay-recommendations-recommendation-out requires "
            "--swissprot-replay-recommendations-out"
        )
    if (
        args.swissprot_replay_recommendations_variant_plan_out
        and not args.swissprot_replay_recommendations_out
    ):
        parser.error(
            "--swissprot-replay-recommendations-variant-plan-out requires "
            "--swissprot-replay-recommendations-out"
        )
    if args.swissprot_replay_recommendations_next_replay_worklist_out:
        if not args.swissprot_replay_recommendations_out:
            parser.error(
                "--swissprot-replay-recommendations-next-replay-worklist-out "
                "requires --swissprot-replay-recommendations-out"
            )
        if not args.swissprot_replay_recommendations_recommendation_out:
            parser.error(
                "--swissprot-replay-recommendations-next-replay-worklist-out "
                "requires --swissprot-replay-recommendations-recommendation-out"
            )
        if not args.swissprot_replay_recommendations_variant_plan_out:
            parser.error(
                "--swissprot-replay-recommendations-next-replay-worklist-out "
                "requires --swissprot-replay-recommendations-variant-plan-out"
            )
    if (
        args.swissprot_replay_recommendations_next_replay_worklist_omit_panel_args
        and not args.swissprot_replay_recommendations_next_replay_worklist_out
    ):
        parser.error(
            "--swissprot-replay-recommendations-next-replay-worklist-omit-panel-args "
            "requires --swissprot-replay-recommendations-next-replay-worklist-out"
        )
    if (
        args.swissprot_replay_recommendations_require_recommendation
        and not args.swissprot_replay_recommendations_out
    ):
        parser.error(
            "--swissprot-replay-recommendations-require-recommendation requires "
            "--swissprot-replay-recommendations-out"
        )
    if (
        args.partial_completion_plan_summary_recommendation_in
        and not args.partial_completion_plan_summary_recommendation_in.exists()
    ):
        parser.error(
            "--partial-completion-plan-summary-recommendation-in does not exist: "
            f"{args.partial_completion_plan_summary_recommendation_in}"
        )
    if args.variant_delta_filter_to_partial_completion_plan_recommendations:
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-partial-completion-plan-recommendations "
                "requires --variant-delta-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--variant-delta-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
        if (
            args.partial_completion_plan_summary_recommendation_split_by_next_stage
            and not variant_delta_summary_filter_group_next_stage(args)
        ):
            parser.error(
                "--variant-delta-filter-to-partial-completion-plan-recommendations "
                "with --partial-completion-plan-summary-recommendation-split-by-next-stage "
                "requires a single partial follow-up stage or explicit "
                "--variant-delta-summary-filter-group-next-stage"
            )
        if (
            len(partial_completion_recommendation_input_next_stages(args)) > 1
            and not variant_delta_summary_filter_group_next_stage(args)
        ):
            parser.error(
                "--variant-delta-filter-to-partial-completion-plan-recommendations "
                "with mixed --partial-completion-plan-summary-recommendation-in "
                "requires explicit --variant-delta-summary-filter-group-next-stage"
            )
    if (
        args.variant_delta_require_partial_completion_candidate_delta_gates
        and not args.variant_delta_filter_to_partial_completion_plan_recommendations
    ):
        parser.error(
            "--variant-delta-require-partial-completion-candidate-delta-gates "
            "requires --variant-delta-filter-to-partial-completion-plan-recommendations"
        )
    if args.post_prefix_graft_variant_plan_out:
        if not args.post_prefix_graft_base_compare_arg:
            parser.error(
                "--post-prefix-graft-variant-plan-out requires "
                "--post-prefix-graft-base-compare-arg"
            )
    if (
        args.post_prefix_graft_variant_plan_recommendation_in
        and not args.post_prefix_graft_variant_plan_out
    ):
        parser.error(
            "--post-prefix-graft-variant-plan-recommendation-in requires "
            "--post-prefix-graft-variant-plan-out"
        )
    if (
        args.post_prefix_graft_variant_plan_recommendation_in
        and not args.post_prefix_graft_variant_plan_recommendation_in.exists()
    ):
        parser.error(
            "--post-prefix-graft-variant-plan-recommendation-in does not exist: "
            f"{args.post_prefix_graft_variant_plan_recommendation_in}"
        )
    if args.post_prefix_graft_variant_plan_filter_to_partial_completion_plan_recommendations:
        if not args.post_prefix_graft_variant_plan_out:
            parser.error(
                "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations "
                "requires --post-prefix-graft-variant-plan-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if (
        args.post_prefix_graft_variant_plan_require_recommendation
        and not post_prefix_graft_variant_plan_recommendation_path(args)
    ):
        parser.error(
            "--post-prefix-graft-variant-plan-require-recommendation requires "
            "--post-prefix-graft-variant-plan-recommendation-in or "
            "--post-prefix-graft-variant-plan-filter-to-partial-completion-plan-recommendations"
        )
    if args.read_terminal_extend_calibration_filter_to_partial_completion_plan_recommendations:
        if (
            not args.read_terminal_candidate_recommendations_out
            or not args.read_terminal_applied_replacement_signals_out
            or not args.read_terminal_guard_effects_out
        ):
            parser.error(
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                "requires --read-terminal-candidate-recommendations-out, "
                "--read-terminal-applied-replacement-signals-out, and "
                "--read-terminal-guard-effects-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--read-terminal-extend-calibration-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if read_terminal_candidate_recommendations_filter_to_partial_completion_plan_recommendations(args):
        if not args.read_terminal_candidate_recommendations_out:
            parser.error(
                "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations "
                "requires --read-terminal-candidate-recommendations-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--read-terminal-candidate-recommendations-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if (
        args.read_terminal_mate_union_recommendations_filter_to_partial_completion_plan_recommendations
    ):
        if not args.read_terminal_mate_union_recommendations_out:
            parser.error(
                "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations "
                "requires --read-terminal-mate-union-recommendations-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--read-terminal-mate-union-recommendations-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if (
        args.boundary_join_candidate_sweeps_filter_to_partial_completion_plan_recommendations
    ):
        if not args.boundary_join_candidate_sweeps_out:
            parser.error(
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations "
                "requires --boundary-join-candidate-sweeps-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--boundary-join-candidate-sweeps-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if read_terminal_applied_replacement_signals_filter_to_partial_completion_plan_recommendations(args):
        if not args.read_terminal_applied_replacement_signals_out:
            parser.error(
                "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations "
                "requires --read-terminal-applied-replacement-signals-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--read-terminal-applied-replacement-signals-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if read_terminal_guard_effects_filter_to_partial_completion_plan_recommendations(args):
        if not args.read_terminal_guard_effects_out:
            parser.error(
                "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations "
                "requires --read-terminal-guard-effects-out"
            )
        if not partial_completion_plan_summary_recommendation_groups_path(args):
            parser.error(
                "--read-terminal-guard-effects-filter-to-partial-completion-plan-recommendations "
                "requires --partial-completion-plan-summary-recommendation-in "
                "or --partial-completion-plan-summary-recommendation-out"
            )
    if variant_delta_filter_to_read_terminal_candidate_recommendations(args):
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-candidate-recommendations "
                "requires --variant-delta-out"
            )
        if not args.read_terminal_candidate_recommendations_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-candidate-recommendations "
                "requires --read-terminal-candidate-recommendations-recommendation-out"
            )
        if args.read_terminal_candidate_recommendations_group_by not in {"all", "columns"}:
            parser.error(
                "--variant-delta-filter-to-read-terminal-candidate-recommendations "
                "requires --read-terminal-candidate-recommendations-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.read_terminal_candidate_recommendations_out,
            recommendation_out=args.read_terminal_candidate_recommendations_recommendation_out,
            option="--read-terminal-candidate-recommendations-recommendation-out",
        )
    if args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations:
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations "
                "requires --variant-delta-out"
            )
        if not args.boundary_join_candidate_sweeps_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations "
                "requires --boundary-join-candidate-sweeps-recommendation-out"
            )
        if args.boundary_join_candidate_sweeps_group_by not in {"all", "columns"}:
            parser.error(
                "--variant-delta-filter-to-boundary-join-candidate-sweep-recommendations "
                "requires --boundary-join-candidate-sweeps-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.boundary_join_candidate_sweeps_out,
            recommendation_out=args.boundary_join_candidate_sweeps_recommendation_out,
            option="--boundary-join-candidate-sweeps-recommendation-out",
        )
    if args.variant_delta_filter_to_read_terminal_mate_union_recommendations:
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-mate-union-recommendations "
                "requires --variant-delta-out"
            )
        if not args.read_terminal_mate_union_recommendations_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-mate-union-recommendations "
                "requires --read-terminal-mate-union-recommendations-recommendation-out"
            )
        if args.read_terminal_mate_union_recommendations_group_by not in {"all", "columns"}:
            parser.error(
                "--variant-delta-filter-to-read-terminal-mate-union-recommendations "
                "requires --read-terminal-mate-union-recommendations-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.read_terminal_mate_union_recommendations_out,
            recommendation_out=args.read_terminal_mate_union_recommendations_recommendation_out,
            option="--read-terminal-mate-union-recommendations-recommendation-out",
        )
    if variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(args):
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations "
                "requires --variant-delta-out"
            )
        if not args.read_terminal_applied_replacement_signals_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations "
                "requires --read-terminal-applied-replacement-signals-recommendation-out"
            )
        if args.read_terminal_applied_replacement_signals_group_by not in {"all", "columns"}:
            parser.error(
                "--variant-delta-filter-to-read-terminal-applied-replacement-signal-recommendations "
                "requires --read-terminal-applied-replacement-signals-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.read_terminal_applied_replacement_signals_out,
            recommendation_out=args.read_terminal_applied_replacement_signals_recommendation_out,
            option="--read-terminal-applied-replacement-signals-recommendation-out",
        )
    if variant_delta_filter_to_read_terminal_guard_effects_recommendations(args):
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-guard-effects-recommendations "
                "requires --variant-delta-out"
            )
        if not args.read_terminal_guard_effects_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-guard-effects-recommendations "
                "requires --read-terminal-guard-effects-recommendation-out"
            )
        if args.read_terminal_guard_effects_group_by not in {"all", "columns"}:
            parser.error(
                "--variant-delta-filter-to-read-terminal-guard-effects-recommendations "
                "requires --read-terminal-guard-effects-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.read_terminal_guard_effects_out,
            recommendation_out=args.read_terminal_guard_effects_recommendation_out,
            option="--read-terminal-guard-effects-recommendation-out",
        )
    if variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
        args
    ):
        if not args.variant_delta_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations "
                "requires --variant-delta-out"
            )
        if not args.read_terminal_support_rejected_replay_recommendations_recommendation_out:
            parser.error(
                "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations "
                "requires --read-terminal-support-rejected-replay-recommendations-recommendation-out"
            )
        if args.read_terminal_support_rejected_replay_recommendations_group_by not in {
            "all",
            "columns",
        }:
            parser.error(
                "--variant-delta-filter-to-read-terminal-support-rejected-replay-recommendations "
                "requires --read-terminal-support-rejected-replay-recommendations-group-by all or columns"
            )
        validate_reused_recommendation_input(
            parser,
            active=True,
            producer_out=args.read_terminal_support_rejected_replay_recommendations_out,
            recommendation_out=args.read_terminal_support_rejected_replay_recommendations_recommendation_out,
            option="--read-terminal-support-rejected-replay-recommendations-recommendation-out",
        )
    if (
        args.read_terminal_candidate_recommendations_per_run_out
        and not args.read_terminal_candidate_recommendations_out
    ):
        parser.error(
            "--read-terminal-candidate-recommendations-per-run-out requires "
            "--read-terminal-candidate-recommendations-out"
        )
    if (
        args.read_terminal_candidate_recommendations_recommendation_out
        and not args.read_terminal_candidate_recommendations_out
        and not variant_delta_filter_to_read_terminal_candidate_recommendations(args)
    ):
        parser.error(
            "--read-terminal-candidate-recommendations-recommendation-out requires "
            "--read-terminal-candidate-recommendations-out"
        )
    if (
        args.read_terminal_candidate_recommendations_variant_plan_out
        and not args.read_terminal_candidate_recommendations_out
    ):
        parser.error(
            "--read-terminal-candidate-recommendations-variant-plan-out requires "
            "--read-terminal-candidate-recommendations-out"
        )
    if (
        args.read_terminal_candidate_recommendations_require_recommendation
        and not args.read_terminal_candidate_recommendations_out
    ):
        parser.error(
            "--read-terminal-candidate-recommendations-require-recommendation requires "
            "--read-terminal-candidate-recommendations-out"
        )
    if (
        args.read_terminal_support_rejected_replay_recommendations_per_run_out
        and not args.read_terminal_support_rejected_replay_recommendations_out
    ):
        parser.error(
            "--read-terminal-support-rejected-replay-recommendations-per-run-out "
            "requires --read-terminal-support-rejected-replay-recommendations-out"
        )
    if (
        args.read_terminal_support_rejected_replay_recommendations_recommendation_out
        and not args.read_terminal_support_rejected_replay_recommendations_out
        and not variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
            args
        )
    ):
        parser.error(
            "--read-terminal-support-rejected-replay-recommendations-recommendation-out "
            "requires --read-terminal-support-rejected-replay-recommendations-out"
        )
    if (
        args.read_terminal_support_rejected_replay_recommendations_variant_plan_out
        and not args.read_terminal_support_rejected_replay_recommendations_out
    ):
        parser.error(
            "--read-terminal-support-rejected-replay-recommendations-variant-plan-out "
            "requires --read-terminal-support-rejected-replay-recommendations-out"
        )
    if (
        args.read_terminal_support_rejected_replay_recommendations_require_recommendation
        and not args.read_terminal_support_rejected_replay_recommendations_out
    ):
        parser.error(
            "--read-terminal-support-rejected-replay-recommendations-require-recommendation "
            "requires --read-terminal-support-rejected-replay-recommendations-out"
        )
    if (
        args.read_terminal_mate_union_recommendations_per_run_out
        and not args.read_terminal_mate_union_recommendations_out
    ):
        parser.error(
            "--read-terminal-mate-union-recommendations-per-run-out requires "
            "--read-terminal-mate-union-recommendations-out"
        )
    if (
        args.read_terminal_mate_union_recommendations_recommendation_out
        and not args.read_terminal_mate_union_recommendations_out
        and not args.variant_delta_filter_to_read_terminal_mate_union_recommendations
    ):
        parser.error(
            "--read-terminal-mate-union-recommendations-recommendation-out requires "
            "--read-terminal-mate-union-recommendations-out"
        )
    if (
        args.read_terminal_mate_union_recommendations_variant_plan_out
        and not args.read_terminal_mate_union_recommendations_out
    ):
        parser.error(
            "--read-terminal-mate-union-recommendations-variant-plan-out requires "
            "--read-terminal-mate-union-recommendations-out"
        )
    if (
        args.read_terminal_mate_union_recommendations_require_recommendation
        and not args.read_terminal_mate_union_recommendations_out
    ):
        parser.error(
            "--read-terminal-mate-union-recommendations-require-recommendation requires "
            "--read-terminal-mate-union-recommendations-out"
        )
    if (
        args.read_terminal_applied_replacement_signals_per_run_out
        and not args.read_terminal_applied_replacement_signals_out
    ):
        parser.error(
            "--read-terminal-applied-replacement-signals-per-run-out requires "
            "--read-terminal-applied-replacement-signals-out"
        )
    if (
        args.read_terminal_applied_replacement_signals_recommendation_out
        and not args.read_terminal_applied_replacement_signals_out
        and not variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(args)
    ):
        parser.error(
            "--read-terminal-applied-replacement-signals-recommendation-out requires "
            "--read-terminal-applied-replacement-signals-out"
        )
    if (
        args.read_terminal_applied_replacement_signals_variant_plan_out
        and not args.read_terminal_applied_replacement_signals_out
    ):
        parser.error(
            "--read-terminal-applied-replacement-signals-variant-plan-out requires "
            "--read-terminal-applied-replacement-signals-out"
        )
    if (
        args.read_terminal_applied_replacement_signals_require_recommendation
        and not args.read_terminal_applied_replacement_signals_out
    ):
        parser.error(
            "--read-terminal-applied-replacement-signals-require-recommendation requires "
            "--read-terminal-applied-replacement-signals-out"
        )
    if (
        args.boundary_join_candidate_sweeps_per_run_out
        and not args.boundary_join_candidate_sweeps_out
    ):
        parser.error(
            "--boundary-join-candidate-sweeps-per-run-out requires "
            "--boundary-join-candidate-sweeps-out"
        )
    if (
        args.boundary_join_candidate_sweeps_recommendation_out
        and not args.boundary_join_candidate_sweeps_out
        and not args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations
    ):
        parser.error(
            "--boundary-join-candidate-sweeps-recommendation-out requires "
            "--boundary-join-candidate-sweeps-out"
        )
    if (
        args.boundary_join_candidate_sweeps_variant_plan_out
        and not args.boundary_join_candidate_sweeps_out
    ):
        parser.error(
            "--boundary-join-candidate-sweeps-variant-plan-out requires "
            "--boundary-join-candidate-sweeps-out"
        )
    if (
        args.boundary_join_candidate_sweeps_variant_plan_out
        and not args.boundary_join_candidate_sweeps_base_compare_arg
    ):
        parser.error(
            "--boundary-join-candidate-sweeps-variant-plan-out requires "
            "--boundary-join-candidate-sweeps-base-compare-arg"
        )
    if (
        args.boundary_join_candidate_sweeps_require_recommendation
        and not args.boundary_join_candidate_sweeps_out
    ):
        parser.error(
            "--boundary-join-candidate-sweeps-require-recommendation requires "
            "--boundary-join-candidate-sweeps-out"
        )
    if (
        args.read_terminal_guard_effects_per_run_out
        and not args.read_terminal_guard_effects_out
    ):
        parser.error(
            "--read-terminal-guard-effects-per-run-out requires "
            "--read-terminal-guard-effects-out"
        )
    if (
        args.read_terminal_guard_effects_recommendation_out
        and not args.read_terminal_guard_effects_out
        and not variant_delta_filter_to_read_terminal_guard_effects_recommendations(args)
    ):
        parser.error(
            "--read-terminal-guard-effects-recommendation-out requires "
            "--read-terminal-guard-effects-out"
        )
    if (
        args.read_terminal_guard_effects_single_recommendation_out
        and not args.read_terminal_guard_effects_out
    ):
        parser.error(
            "--read-terminal-guard-effects-single-recommendation-out requires "
            "--read-terminal-guard-effects-out"
        )
    if (
        args.read_terminal_guard_effects_variant_plan_out
        and not args.read_terminal_guard_effects_out
    ):
        parser.error(
            "--read-terminal-guard-effects-variant-plan-out requires "
            "--read-terminal-guard-effects-out"
        )
    if (
        args.read_terminal_guard_effects_require_recommendation
        and not args.read_terminal_guard_effects_out
    ):
        parser.error(
            "--read-terminal-guard-effects-require-recommendation requires "
            "--read-terminal-guard-effects-out"
        )
    if (
        args.read_terminal_guard_effects_require_single_recommendation
        and not args.read_terminal_guard_effects_out
    ):
        parser.error(
            "--read-terminal-guard-effects-require-single-recommendation requires "
            "--read-terminal-guard-effects-out"
        )


def validate_compare_variant_plan_inputs(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
) -> None:
    for path in args.compare_variant_plan:
        if not path.exists():
            parser.error(f"--compare-variant-plan does not exist: {path}")
        try:
            specs = compare_variant_specs_from_plan(path)
        except SystemExit as exc:
            parser.error(str(exc))
        if not specs:
            parser.error(f"{path}: no replay-ready compare variants")


def apply_swissprot_next_replay_worklist_args(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
) -> None:
    path = args.swissprot_replay_recommendations_next_replay_worklist_in
    if path is None:
        return
    if args.swissprot_replay_recommendations_next_replay_args_in:
        parser.error(
            "--swissprot-replay-recommendations-next-replay-worklist-in cannot "
            "be combined with "
            "--swissprot-replay-recommendations-next-replay-args-in"
        )
    if not path.exists():
        parser.error(
            "--swissprot-replay-recommendations-next-replay-worklist-in does "
            f"not exist: {path}"
        )
    line_no, row = select_swissprot_next_replay_row(
        parser,
        path,
        args.swissprot_replay_recommendations_next_replay_group,
        args.swissprot_replay_recommendations_next_replay_rank_profile,
        args.swissprot_replay_recommendations_next_replay_max_rank_priority,
        payload_field="next_replay_args_in",
        payload_label="next_replay_args_in",
    )
    args.swissprot_next_replay_worklist_metadata = (
        swissprot_next_replay_worklist_metadata(path, line_no, row)
    )
    args.swissprot_replay_recommendations_next_replay_args_in = (
        swissprot_next_replay_worklist_path_value(
            parser,
            path,
            line_no,
            row,
            "next_replay_args_in",
        )
    )
    group = row.get("next_replay_group_arg", "") or row.get("group", "")
    if group:
        args.swissprot_replay_recommendations_next_replay_group = group
    rank_profile = (
        row.get("next_replay_rank_profile_arg", "")
        or row.get("replay_rank_profile", "")
    )
    if rank_profile:
        args.swissprot_replay_recommendations_next_replay_rank_profile = rank_profile
    max_rank_priority = (
        row.get("next_replay_max_rank_priority_arg", "")
        or row.get("replay_rank_priority", "")
    )
    if max_rank_priority:
        args.swissprot_replay_recommendations_next_replay_max_rank_priority = (
            swissprot_next_replay_worklist_int_value(
                parser,
                path,
                line_no,
                "next_replay_max_rank_priority_arg",
                max_rank_priority,
            )
        )
    strict_delta_out = row.get("next_replay_strict_delta_out", "")
    if (
        strict_delta_out
        and not args.swissprot_replay_recommendations_next_replay_strict_delta_out
    ):
        args.swissprot_replay_recommendations_next_replay_strict_delta_out = Path(
            strict_delta_out
        )
    audit_out = row.get("next_replay_audit_out", "")
    if audit_out and not args.swissprot_replay_recommendations_next_replay_audit_out:
        args.swissprot_replay_recommendations_next_replay_audit_out = Path(audit_out)


def swissprot_next_replay_worklist_path_value(
    parser: argparse.ArgumentParser,
    path: Path,
    line_no: int,
    row: dict[str, str],
    field: str,
) -> Path:
    value = row.get(field, "").strip()
    if not value:
        parser.error(f"{path}:{line_no}: missing {field}")
    return Path(value)


def swissprot_next_replay_worklist_int_value(
    parser: argparse.ArgumentParser,
    path: Path,
    line_no: int,
    field: str,
    value: str,
) -> int:
    try:
        return int(value)
    except ValueError:
        parser.error(f"{path}:{line_no}: invalid {field}: {value!r}")


def swissprot_next_replay_worklist_metadata(
    source: Path,
    line_no: int,
    row: dict[str, str],
) -> dict[str, str]:
    return {
        "source_path": str(source),
        "source_line": str(line_no),
        "group": row.get("group", ""),
        "compare_variant": row.get("compare_variant", ""),
        "replay_rank_profile": row.get("replay_rank_profile", ""),
        "replay_rank_priority": row.get("replay_rank_priority", ""),
    }


def apply_swissprot_next_replay_args(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
) -> None:
    path = args.swissprot_replay_recommendations_next_replay_args_in
    if path is None:
        if args.swissprot_replay_recommendations_next_replay_audit_out:
            parser.error(
                "--swissprot-replay-recommendations-next-replay-audit-out "
                "requires --swissprot-replay-recommendations-next-replay-args-in"
            )
        return
    if not path.exists():
        parser.error(
            "--swissprot-replay-recommendations-next-replay-args-in does not exist: "
            f"{path}"
        )
    line_no, row = select_swissprot_next_replay_row(
        parser,
        path,
        args.swissprot_replay_recommendations_next_replay_group,
        args.swissprot_replay_recommendations_next_replay_rank_profile,
        args.swissprot_replay_recommendations_next_replay_max_rank_priority,
    )
    arg_text = row.get("next_replay_panel_args", "").strip()
    try:
        tokens = shlex.split(arg_text)
    except ValueError as exc:
        parser.error(f"{path}: invalid next_replay_panel_args: {exc}")
    apply_swissprot_next_replay_tokens(parser, args, tokens, path)
    args.swissprot_next_replay_command_metadata = swissprot_next_replay_command_metadata(
        path,
        line_no,
        row,
        args,
    )
    if args.swissprot_replay_recommendations_next_replay_audit_out:
        write_tsv(
            args.swissprot_replay_recommendations_next_replay_audit_out,
            [swissprot_next_replay_audit_row(path, line_no, row, tokens, args)],
        )


def swissprot_next_replay_command_metadata(
    source: Path,
    line_no: int,
    row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    metadata = {
        "swissprot_next_replay_source_path": str(source),
        "swissprot_next_replay_source_line": str(line_no),
        "swissprot_next_replay_group": row.get("group", ""),
        "swissprot_next_replay_compare_variant": row.get("compare_variant", ""),
        "swissprot_next_replay_rank_profile": row.get("replay_rank_profile", ""),
        "swissprot_next_replay_rank_priority": row.get("replay_rank_priority", ""),
    }
    worklist = getattr(args, "swissprot_next_replay_worklist_metadata", {})
    if worklist:
        metadata.update(
            {
                "swissprot_next_replay_worklist_source_path": worklist.get(
                    "source_path",
                    "",
                ),
                "swissprot_next_replay_worklist_source_line": worklist.get(
                    "source_line",
                    "",
                ),
                "swissprot_next_replay_worklist_group": worklist.get("group", ""),
                "swissprot_next_replay_worklist_compare_variant": worklist.get(
                    "compare_variant",
                    "",
                ),
                "swissprot_next_replay_worklist_rank_profile": worklist.get(
                    "replay_rank_profile",
                    "",
                ),
                "swissprot_next_replay_worklist_rank_priority": worklist.get(
                    "replay_rank_priority",
                    "",
                ),
            }
        )
    return metadata


def annotate_swissprot_next_replay_command_rows(
    command_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> None:
    metadata = getattr(args, "swissprot_next_replay_command_metadata", None)
    if not metadata:
        return
    for row in command_rows:
        row.update(metadata)


def select_swissprot_next_replay_row(
    parser: argparse.ArgumentParser,
    path: Path,
    group: str,
    rank_profile: str = "",
    max_rank_priority: int | None = None,
    payload_field: str = "next_replay_panel_args",
    payload_label: str = "next_replay_panel_args",
) -> tuple[int, dict[str, str]]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = set(reader.fieldnames or [])
        required = {"recommended", payload_field}
        if group:
            required.add("group")
        if rank_profile:
            required.add("replay_rank_profile")
        if max_rank_priority is not None:
            required.add("replay_rank_priority")
        missing = required - fieldnames
        if missing:
            parser.error(
                f"{path} is missing required column(s): {', '.join(sorted(missing))}"
            )
        eligible: list[tuple[int, dict[str, str]]] = []
        for line_no, row in enumerate(reader, start=2):
            if row.get("recommended", "").strip().lower() != "true":
                continue
            if group and row.get("group", "") != group:
                continue
            if rank_profile and row.get("replay_rank_profile", "") != rank_profile:
                continue
            if max_rank_priority is not None and not row_rank_priority_at_most(
                row,
                max_rank_priority,
            ):
                continue
            if not row.get(payload_field, "").strip():
                continue
            eligible.append((line_no, row))
    if not eligible:
        suffix = swissprot_next_replay_selection_suffix(
            group,
            rank_profile,
            max_rank_priority,
        )
        parser.error(f"{path}: no recommended {payload_label} row{suffix}")
    if len(eligible) > 1:
        if group:
            suffix = swissprot_next_replay_selection_suffix(
                group,
                rank_profile,
                max_rank_priority,
            )
            parser.error(f"{path}: multiple {payload_label} rows{suffix}")
        parser.error(
            f"{path}: multiple {payload_label} rows; pass "
            "--swissprot-replay-recommendations-next-replay-group or a "
            "next-replay rank filter"
        )
    return eligible[0]


def row_rank_priority_at_most(row: dict[str, str], maximum: int) -> bool:
    try:
        value = int(row.get("replay_rank_priority", ""))
    except ValueError:
        return False
    return value <= maximum


def swissprot_next_replay_selection_suffix(
    group: str,
    rank_profile: str,
    max_rank_priority: int | None,
) -> str:
    filters = []
    if group:
        filters.append(f"group {group!r}")
    if rank_profile:
        filters.append(f"replay_rank_profile {rank_profile!r}")
    if max_rank_priority is not None:
        filters.append(f"replay_rank_priority <= {max_rank_priority}")
    return f" for {', '.join(filters)}" if filters else ""


def swissprot_next_replay_audit_row(
    source: Path,
    line_no: int,
    row: dict[str, str],
    tokens: list[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    worklist = getattr(args, "swissprot_next_replay_worklist_metadata", {})
    values = {
        "source_path": str(source),
        "source_line": str(line_no),
        "worklist_source_path": worklist.get("source_path", ""),
        "worklist_source_line": worklist.get("source_line", ""),
        "worklist_group": worklist.get("group", ""),
        "worklist_compare_variant": worklist.get("compare_variant", ""),
        "worklist_replay_rank_profile": worklist.get("replay_rank_profile", ""),
        "worklist_replay_rank_priority": worklist.get("replay_rank_priority", ""),
        "group": row.get("group", ""),
        "recommended": row.get("recommended", ""),
        "recommendation_rank": row.get("recommendation_rank", ""),
        "recommendation_status": row.get("recommendation_status", ""),
        "recommendation_reason": row.get("recommendation_reason", ""),
        "recommendation_score": row.get("recommendation_score", ""),
        "compare_variant": row.get("compare_variant", ""),
        "required_report_sum": row.get("required_report_sum", ""),
        "replay_rank_profile": row.get("replay_rank_profile", ""),
        "replay_rank_priority": row.get("replay_rank_priority", ""),
        "filter_expression": row.get("filter_expression", ""),
        "next_replay_strict_delta_out": row.get("next_replay_strict_delta_out", ""),
        "applied_variant_delta_base": variant_delta_base_label(args),
        "applied_variant_delta_new": variant_delta_new_label(args),
        "applied_variant_delta_tool": args.variant_delta_tool,
        "applied_variant_delta_out": str(args.variant_delta_out or ""),
        "applied_summary_filter_group_compare_variant": (
            args.variant_delta_summary_filter_group_compare_variant
        ),
        "applied_compare_variant_labels": ";".join(
            safe_label(label) for label, _extra in args.compare_variant
        ),
        "applied_compare_variant_plan_paths": ";".join(
            str(path) for path in args.compare_variant_plan
        ),
        "applied_summary_filter_group_paths": ";".join(
            str(path) for path in args.variant_delta_summary_filter_groups
        ),
        "next_replay_panel_args_token_count": str(len(tokens)),
        "next_replay_panel_args": row.get("next_replay_panel_args", ""),
    }
    return {field: values.get(field, "") for field in SWISSPROT_NEXT_REPLAY_AUDIT_FIELDS}


def apply_swissprot_next_replay_tokens(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
    tokens: list[str],
    source: Path,
) -> None:
    index = 0
    while index < len(tokens):
        flag = tokens[index]
        if flag == "--compare-variant":
            label, extra = require_handoff_values(parser, source, tokens, index, 2)
            append_unique_compare_variant(args.compare_variant, label, extra)
            index += 3
        elif flag == "--compare-variant-plan":
            (path_text,) = require_handoff_values(parser, source, tokens, index, 1)
            append_unique_path(args.compare_variant_plan, Path(path_text))
            index += 2
        elif flag == "--variant-delta-new":
            (value,) = require_handoff_values(parser, source, tokens, index, 1)
            set_handoff_scalar(
                parser,
                args,
                "variant_delta_new",
                value,
                default="",
                source=source,
            )
            index += 2
        elif flag == "--variant-delta-base":
            (value,) = require_handoff_values(parser, source, tokens, index, 1)
            set_handoff_scalar(
                parser,
                args,
                "variant_delta_base",
                value,
                default="default",
                source=source,
            )
            index += 2
        elif flag == "--variant-delta-tool":
            (value,) = require_handoff_values(parser, source, tokens, index, 1)
            set_handoff_scalar(
                parser,
                args,
                "variant_delta_tool",
                value,
                default="mintx",
                source=source,
            )
            index += 2
        elif flag == "--variant-delta-summary-filter-groups":
            (path_text,) = require_handoff_values(parser, source, tokens, index, 1)
            append_unique_path(args.variant_delta_summary_filter_groups, Path(path_text))
            index += 2
        elif flag == "--variant-delta-summary-filter-group-compare-variant":
            (value,) = require_handoff_values(parser, source, tokens, index, 1)
            set_handoff_scalar(
                parser,
                args,
                "variant_delta_summary_filter_group_compare_variant",
                value,
                default="",
                source=source,
            )
            index += 2
        elif flag == "--variant-delta-out":
            (path_text,) = require_handoff_values(parser, source, tokens, index, 1)
            delta_out = (
                args.swissprot_replay_recommendations_next_replay_strict_delta_out
                or Path(path_text)
            )
            set_handoff_scalar(
                parser,
                args,
                "variant_delta_out",
                delta_out,
                default=None,
                source=source,
            )
            index += 2
        else:
            parser.error(f"{source}: unsupported next_replay_panel_args option: {flag}")


def require_handoff_values(
    parser: argparse.ArgumentParser,
    source: Path,
    tokens: list[str],
    flag_index: int,
    count: int,
) -> tuple[str, ...]:
    flag = tokens[flag_index]
    start = flag_index + 1
    end = start + count
    if end > len(tokens):
        parser.error(f"{source}: {flag} expects {count} value(s)")
    return tuple(tokens[start:end])


def append_unique_compare_variant(
    values: list[list[str]],
    label: str,
    extra: str,
) -> None:
    value = [label, extra]
    if value not in values:
        values.append(value)


def append_unique_path(values: list[Path], path: Path) -> None:
    if path not in values:
        values.append(path)


def set_handoff_scalar(
    parser: argparse.ArgumentParser,
    args: argparse.Namespace,
    attr: str,
    value: str | Path,
    *,
    default: str | Path | None,
    source: Path,
) -> None:
    current = getattr(args, attr)
    if current not in {None, "", default} and current != value:
        option = attr.replace("_", "-")
        parser.error(
            f"{source}: next_replay_panel_args conflicts with existing --{option}: "
            f"{current} != {value}"
        )
    setattr(args, attr, value)


def validate_reused_recommendation_input(
    parser: argparse.ArgumentParser,
    *,
    active: bool,
    producer_out: Path | None,
    recommendation_out: Path | None,
    option: str,
) -> None:
    if not active or producer_out or recommendation_out is None:
        return
    if not recommendation_out.exists():
        parser.error(f"{option} does not exist: {recommendation_out}")


def apply_read_terminal_extend_calibration_out_prefix(args: argparse.Namespace) -> None:
    prefix = args.read_terminal_extend_calibration_out_prefix
    if not prefix:
        return
    defaults = [
        ("read_terminal_candidate_recommendations_out", ".candidate.tsv"),
        (
            "read_terminal_candidate_recommendations_recommendation_out",
            ".candidate.rank1.tsv",
        ),
        (
            "read_terminal_candidate_recommendations_variant_plan_out",
            ".candidate.variant_plan.tsv",
        ),
        ("read_terminal_applied_replacement_signals_out", ".replacement.tsv"),
        (
            "read_terminal_applied_replacement_signals_recommendation_out",
            ".replacement.rank1.tsv",
        ),
        (
            "read_terminal_applied_replacement_signals_variant_plan_out",
            ".replacement.variant_plan.tsv",
        ),
        ("read_terminal_guard_effects_out", ".guard.tsv"),
        (
            "read_terminal_guard_effects_recommendation_out",
            ".guard.recommendations.tsv",
        ),
        ("read_terminal_guard_effects_variant_plan_out", ".guard.variant_plan.tsv"),
    ]
    for attr, suffix in defaults:
        if getattr(args, attr) is None:
            setattr(args, attr, Path(f"{prefix}{suffix}"))


def load_references(args: argparse.Namespace) -> list[ReferenceSpec]:
    references = [] if args.panel == "none" else list(BUILTIN_PANELS[args.panel])
    for path in args.reference_tsv:
        references.extend(read_reference_tsv(path))
    if not references:
        raise SystemExit("no references selected")
    labels = [spec.label for spec in references]
    duplicates = sorted({label for label in labels if labels.count(label) > 1})
    if duplicates:
        raise SystemExit(f"duplicate reference labels: {', '.join(duplicates)}")
    return references


def read_reference_tsv(path: Path) -> list[ReferenceSpec]:
    references: list[ReferenceSpec] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"label", "provider", "species"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"{path} is missing required column(s): {', '.join(sorted(missing))}")
        for line_no, row in enumerate(reader, 2):
            if not row.get("label") or row["label"].startswith("#"):
                continue
            max_transcripts = parse_int_field(path, line_no, row.get("max_transcripts", ""))
            min_transcript_len = parse_int_field(path, line_no, row.get("min_transcript_len", ""))
            references.append(
                ReferenceSpec(
                    label=safe_label(row["label"]),
                    provider=row["provider"],
                    species=row["species"],
                    division=row.get("division") or "vertebrates",
                    transcript_fasta=row.get("transcript_fasta", ""),
                    expression_tsv=row.get("expression_tsv", ""),
                    expression_gct=row.get("expression_gct", ""),
                    expression_tissue=row.get("expression_tissue", ""),
                    include_biotypes=tuple(parse_csv_list(row.get("include_biotype", ""))),
                    min_transcript_len=min_transcript_len,
                    max_transcripts=max_transcripts,
                    copy_group_source=row.get("copy_group_source", ""),
                )
            )
    return references


def parse_int_field(path: Path, line_no: int, value: str | None) -> int:
    if not value:
        return 0
    try:
        parsed = int(value)
    except ValueError:
        raise SystemExit(f"invalid integer at {path}:{line_no}: {value!r}")
    if parsed < 0:
        raise SystemExit(f"integer must be >= 0 at {path}:{line_no}: {value!r}")
    return parsed


def apply_reference_defaults(spec: ReferenceSpec, args: argparse.Namespace) -> ReferenceSpec:
    include_biotypes = tuple(parse_csv_list(",".join(args.include_biotype))) or spec.include_biotypes
    max_transcripts = spec.max_transcripts or args.max_transcripts
    min_transcript_len = spec.min_transcript_len or args.min_transcript_len
    copy_group_source = spec.copy_group_source or args.copy_group_source
    return replace(
        spec,
        label=safe_label(spec.label),
        include_biotypes=include_biotypes,
        max_transcripts=max_transcripts,
        min_transcript_len=min_transcript_len,
        copy_group_source=copy_group_source,
    )


def parse_scenarios(values: list[str]) -> list[Scenario]:
    if not values:
        values = ["fresh:uniform:0", "degraded:exponential-3prime:3"]
    scenarios = []
    for value in values:
        fields = value.split(":")
        if len(fields) != 3:
            raise SystemExit(f"invalid --scenario {value!r}; expected label:bias:strength")
        label, bias, strength_text = fields
        try:
            strength = float(strength_text)
        except ValueError:
            raise SystemExit(f"invalid scenario degradation strength: {strength_text!r}")
        if strength < 0 or not is_finite(strength):
            raise SystemExit(f"scenario degradation strength must be finite and >= 0: {value!r}")
        scenarios.append(Scenario(safe_label(label), bias, strength))
    labels = [scenario.label for scenario in scenarios]
    duplicates = sorted({label for label in labels if labels.count(label) > 1})
    if duplicates:
        raise SystemExit(f"duplicate scenario labels: {', '.join(duplicates)}")
    return scenarios


def parse_seeds(text: str) -> list[int]:
    seeds = []
    for field in text.split(","):
        field = field.strip()
        if not field:
            continue
        try:
            seed = int(field)
        except ValueError:
            raise SystemExit(f"invalid seed: {field!r}")
        if seed <= 0:
            raise SystemExit(f"seed must be > 0: {seed}")
        seeds.append(seed)
    if not seeds:
        raise SystemExit("--seeds did not contain any seed")
    return seeds


def build_prepare_cmd(spec: ReferenceSpec, ref_dir: Path, args: argparse.Namespace) -> list[str]:
    cmd = [
        sys.executable,
        str(PREPARE_SCRIPT),
        "--provider",
        spec.provider,
        "--species",
        spec.species,
        "--division",
        spec.division,
        "--outdir",
        str(ref_dir),
        "--copy-group-source",
        spec.copy_group_source,
        "--gene-expression-mode",
        args.gene_expression_mode,
    ]
    if spec.transcript_fasta:
        cmd.extend(["--transcript-fasta", spec.transcript_fasta])
    if spec.expression_tsv:
        cmd.extend(["--expression-tsv", spec.expression_tsv])
    if spec.expression_gct:
        cmd.extend(["--expression-gct", spec.expression_gct])
    if spec.expression_tissue:
        cmd.extend(["--expression-tissue", spec.expression_tissue])
    for biotype in spec.include_biotypes:
        cmd.extend(["--include-biotype", biotype])
    if spec.min_transcript_len:
        cmd.extend(["--min-transcript-len", str(spec.min_transcript_len)])
    if spec.max_transcripts:
        cmd.extend(["--max-transcripts", str(spec.max_transcripts)])
    if args.force:
        cmd.append("--force")
    return cmd


def build_simulate_cmd(
    spec: ReferenceSpec,
    ref_dir: Path,
    sim_prefix: Path,
    scenario: Scenario,
    seed: int,
    args: argparse.Namespace,
) -> list[str]:
    return [
        args.mintx_bin,
        "simulate",
        "-o",
        str(sim_prefix),
        "--transcript-fasta",
        str(ref_dir / "real_transcripts.fa"),
        "--gene-map",
        str(ref_dir / "gene_map.tsv"),
        "--expression-tsv",
        str(ref_dir / "expression.tsv"),
        "--fragments",
        str(args.fragments),
        "--read-len",
        str(args.read_len),
        "--frag-mean",
        str(args.frag_mean),
        "--error-rate",
        str(args.error_rate),
        "--positional-bias",
        scenario.positional_bias,
        "--degradation-strength",
        f"{scenario.degradation_strength:.12g}",
        "--seed",
        str(seed),
    ]


def build_compare_cmd(
    sim_prefix: Path,
    compare_dir: Path,
    args: argparse.Namespace,
    variant: CompareVariant | None = None,
) -> list[str]:
    left = sim_prefix.with_name(sim_prefix.name + "_1.fq")
    right = sim_prefix.with_name(sim_prefix.name + "_2.fq")
    cmd = [
        sys.executable,
        str(COMPARE_SCRIPT),
        "--left",
        str(left),
        "--right",
        str(right),
        "--truth",
        str(sim_prefix.with_name(sim_prefix.name + ".transcripts.fa")),
        "--outdir",
        str(compare_dir),
        "--tools",
        args.tools,
        "--threads",
        str(max(1, args.threads)),
        "--repeats",
        str(max(1, args.repeats)),
        "--mintx-bin",
        args.mintx_bin,
        "--mintx-revcomp-right",
        "--mintx-counter",
        args.mintx_counter,
        "--k",
        str(args.k),
        "--min-count",
        str(args.min_count),
        "--min-len",
        str(args.min_len),
        "--mintx-component-preset",
        args.mintx_component_preset,
        "--mintx-component-prune-exact-delete-preset",
        args.mintx_component_prune_exact_delete_preset,
        "--mintx-component-prune-exact-delete-min-deleted-bases",
        str(args.mintx_component_prune_exact_delete_min_deleted_bases),
        "--mintx-component-prune-exact-delete-max-source-targets",
        str(args.mintx_component_prune_exact_delete_max_source_targets),
        "--mintx-component-prune-exact-delete-max-abundance-fraction-ratio",
        f"{args.mintx_component_prune_exact_delete_max_abundance_fraction_ratio:.12g}",
        "--mintx-component-prune-exact-delete-max-target-unique-kmers",
        str(args.mintx_component_prune_exact_delete_max_target_unique_kmers),
        "--mintx-component-read-terminal-extend-preset",
        args.mintx_component_read_terminal_extend_preset,
        "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
        f"{args.mintx_component_read_terminal_extend_prefix_max_same_component_shared_fraction_increase:.12g}",
        "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
        f"{args.mintx_component_read_terminal_extend_suffix_max_same_component_shared_fraction_increase:.12g}",
        "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
        f"{args.mintx_component_read_terminal_extend_prefix_max_terminal_same_component_shared_fraction:.12g}",
        "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
        f"{args.mintx_component_read_terminal_extend_suffix_max_terminal_same_component_shared_fraction:.12g}",
        "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
        args.mintx_component_read_terminal_extend_require_max_shared_path_relation,
        "--mintx-component-read-terminal-extend-prefix-min-contained-records",
        str(args.mintx_component_read_terminal_extend_prefix_min_contained_records),
        "--mintx-component-read-terminal-extend-suffix-min-contained-records",
        str(args.mintx_component_read_terminal_extend_suffix_min_contained_records),
        "--mintx-component-read-terminal-post-prefix-graft-min-anchor-bases",
        str(args.mintx_component_read_terminal_post_prefix_graft_min_anchor_bases),
        "--mintx-component-read-terminal-post-prefix-graft-min-added-bases",
        str(args.mintx_component_read_terminal_post_prefix_graft_min_added_bases),
        "--mintx-component-read-terminal-post-prefix-graft-max-patches",
        str(args.mintx_component_read_terminal_post_prefix_graft_max_patches),
        "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
        str(args.mintx_component_read_terminal_post_prefix_graft_min_replaced_sources),
        "--mintx-component-read-terminal-post-prefix-graft-min-contained-records",
        str(args.mintx_component_read_terminal_post_prefix_graft_min_contained_records),
    ]
    applied_summary = read_terminal_applied_summary_value(args)
    if applied_summary:
        cmd.extend(
            [
                "--mintx-component-read-terminal-applied-summary",
                applied_summary,
                "--mintx-component-read-terminal-applied-summary-guard",
                args.mintx_component_read_terminal_applied_summary_guard,
            ]
        )
        if args.mintx_component_read_terminal_applied_summary_replacement_signal:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-applied-summary-replacement-signal",
                    args.mintx_component_read_terminal_applied_summary_replacement_signal,
                ]
            )
    candidate_summary = read_terminal_candidate_summary_value(args)
    if candidate_summary:
        cmd.extend(
            [
                "--mintx-component-read-terminal-candidate-summary",
                candidate_summary,
            ]
        )
        for field in args.mintx_component_read_terminal_candidate_summary_gate_field:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-candidate-summary-gate-field",
                    field,
                ]
            )
        for gate in args.mintx_component_read_terminal_candidate_summary_compound_gate:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-candidate-summary-compound-gate",
                    gate,
                ]
            )
        relation_guard = read_terminal_candidate_summary_relation_guard_value(args)
        if relation_guard != "any":
            cmd.extend(
                [
                    "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
                    relation_guard,
                ]
            )
    support_rejected_replay = read_terminal_support_rejected_replay_value(args)
    if support_rejected_replay:
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay",
                support_rejected_replay,
            ]
        )
    if args.mintx_component_read_terminal_support_rejected_replay_as_assembly:
        cmd.append("--mintx-component-read-terminal-support-rejected-replay-as-assembly")
    for status in read_terminal_support_rejected_replay_status_values(args):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-status",
                status,
            ]
        )
    for novelty_status in read_terminal_support_rejected_replay_novelty_status_values(args):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
                novelty_status,
            ]
        )
    for side in read_terminal_support_rejected_replay_side_values(args):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-side",
                side,
            ]
        )
    for candidate_id in args.mintx_component_read_terminal_support_rejected_replay_candidate_id:
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-candidate-id",
                candidate_id,
            ]
        )
    if args.mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv:
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-tsv",
                args.mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv,
            ]
        )
    if (
        args.mintx_component_read_terminal_support_rejected_replay_candidate_filter_from_partial_targets
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-from-partial-targets",
                args.mintx_component_read_terminal_support_rejected_replay_candidate_filter_from_partial_targets,
            ]
        )
    if (
        args.mintx_component_read_terminal_support_rejected_replay_min_boundary_container_records
        is not None
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records",
                str(
                    args.mintx_component_read_terminal_support_rejected_replay_min_boundary_container_records
                ),
            ]
        )
    if (
        args.mintx_component_read_terminal_support_rejected_replay_max_trimmed_extension_bases
        is not None
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_replay_max_trimmed_extension_bases
                ),
            ]
        )
    if (
        args.mintx_component_read_terminal_support_rejected_replay_min_source_mean_cov
        is not None
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-min-source-mean-cov",
                f"{args.mintx_component_read_terminal_support_rejected_replay_min_source_mean_cov:.12g}",
            ]
        )
    if (
        args.mintx_component_read_terminal_support_rejected_replay_max_component_introduced_novel_kmers
        is not None
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-max-component-introduced-novel-kmers",
                str(
                    args.mintx_component_read_terminal_support_rejected_replay_max_component_introduced_novel_kmers
                ),
            ]
        )
    for value, option, formatter in [
        (
            args.mintx_component_read_terminal_support_rejected_replay_min_candidate_contains_same_component_records,
            "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contains-same-component-records",
            str,
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_min_candidate_contained_by_same_component_records,
            "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contained-by-same-component-records",
            str,
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_min_candidate_max_same_component_shared_fraction,
            "--mintx-component-read-terminal-support-rejected-replay-min-candidate-max-same-component-shared-fraction",
            lambda item: f"{item:.12g}",
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_min_candidate_terminal_same_component_shared_fraction,
            "--mintx-component-read-terminal-support-rejected-replay-min-candidate-terminal-same-component-shared-fraction",
            lambda item: f"{item:.12g}",
        ),
    ]:
        if value is not None:
            cmd.extend([option, formatter(value)])
    if args.mintx_component_read_terminal_support_rejected_replay_allow_primary_shorter_sequence_added_bases:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_allow_shorter_sequence_added_bases:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases"
        )
    for value, option, formatter in [
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_candidate_max_same_component_shared_fraction,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction",
            lambda item: f"{item:.12g}",
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_candidate_terminal_same_component_shared_fraction,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
            lambda item: f"{item:.12g}",
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_source_mean_cov,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov",
            lambda item: f"{item:.12g}",
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_max_component_introduced_novel_kmers,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers",
            str,
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
            str,
        ),
        (
            args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_max_trimmed_extension_bases,
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases",
            str,
        ),
    ]:
        if value is not None:
            cmd.extend([option, formatter(value)])
    for value in (
        args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_require_candidate_max_same_component_shared_path_relation
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                value,
            ]
        )
    for value in (
        args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_require_candidate_terminal_same_component_shared_path_relation
    ):
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                value,
            ]
        )
    if args.mintx_component_read_terminal_support_rejected_replay_same_component_rescue_append_no_source_subsequence:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-append-no-source-subsequence"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_resolve_record_idx_by_path:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-resolve-record-idx-by-path"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_copy_source_extension_rows:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-copy-source-extension-rows"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_allow_non_boundary_source:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_allow_non_exact_boundary:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary"
        )
    if args.mintx_component_read_terminal_support_rejected_replay_allow_cross_component_boundary:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary"
        )
    if args.mintx_component_read_terminal_support_rejected_stitch:
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-stitch",
                args.mintx_component_read_terminal_support_rejected_stitch,
                "--mintx-component-read-terminal-support-rejected-stitch-min-overlap-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_overlap_bases
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-max-overlap-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_max_overlap_bases
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-max-added-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_max_added_bases
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-junction-read-support",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_junction_read_support
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-junction-anchor",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_junction_anchor
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-max-junction-anchor",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_max_junction_anchor
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-junction-supported-max-anchor",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_junction_supported_max_anchor
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-support",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_junction_pair_support
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-supported-max-anchor",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_junction_pair_supported_max_anchor
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-records",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_consolidated_records
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-extra-records",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_consolidated_extra_records
                ),
                "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-read-pair-bridge-score",
                str(
                    args.mintx_component_read_terminal_support_rejected_stitch_min_consolidated_read_pair_bridge_score
                ),
            ]
        )
        if args.mintx_component_read_terminal_support_rejected_stitch_candidates:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-support-rejected-stitch-candidates",
                    args.mintx_component_read_terminal_support_rejected_stitch_candidates,
                ]
            )
        if args.mintx_component_read_terminal_support_rejected_stitch_source_context:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-support-rejected-stitch-source-context",
                    args.mintx_component_read_terminal_support_rejected_stitch_source_context,
                ]
            )
        if (
            args.mintx_component_read_terminal_support_rejected_stitch_source_extension_copy_sources
        ):
            cmd.append(
                "--mintx-component-read-terminal-support-rejected-stitch-source-extension-copy-sources"
            )
        if (
            args.mintx_component_read_terminal_support_rejected_stitch_require_overlap_covers_source_extension
        ):
            cmd.append(
                "--mintx-component-read-terminal-support-rejected-stitch-require-overlap-covers-source-extension"
            )
    if args.mintx_component_read_terminal_support_rejected_stitch_as_assembly:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-stitch-as-assembly"
        )
    if args.mintx_component_read_terminal_support_rejected_stitch_drop_targets:
        cmd.append(
            "--mintx-component-read-terminal-support-rejected-stitch-drop-targets"
        )
    if args.mintx_component_read_terminal_support_rejected_native_replay:
        cmd.extend(
            [
                "--mintx-component-read-terminal-support-rejected-native-replay",
                "--mintx-component-read-terminal-support-rejected-native-replay-min-extension-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_native_replay_min_extension_bases
                ),
                "--mintx-component-read-terminal-support-rejected-native-replay-max-extension-bases",
                str(
                    args.mintx_component_read_terminal_support_rejected_native_replay_max_extension_bases
                ),
            ]
        )
    mate_union_summary = read_terminal_mate_union_summary_value(args)
    if mate_union_summary:
        cmd.extend(
            [
                "--mintx-component-read-terminal-mate-union-summary",
                mate_union_summary,
                "--mintx-component-read-terminal-mate-union-min-overlap",
                str(args.mintx_component_read_terminal_mate_union_min_overlap),
                "--mintx-component-read-terminal-mate-union-alignment-mode",
                args.mintx_component_read_terminal_mate_union_alignment_mode,
                "--mintx-component-read-terminal-mate-union-component-mate-scan",
                args.mintx_component_read_terminal_mate_union_component_mate_scan,
                "--mintx-component-read-terminal-mate-union-require-path-relation",
                args.mintx_component_read_terminal_mate_union_require_path_relation,
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-evaluated",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_truth_evaluated:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-supported",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_truth_supported:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-truth",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_contains_truth:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-component-records",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_contains_component_records:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_component_records:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-anchor-score",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_anchor_score:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-candidate-truth-supported",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_candidate_truth_supported:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-truth-class-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_truth_class_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-terminal-gap-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_terminal_gap_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-candidate-truth-supported",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_candidate_truth_supported:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-truth-class-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_truth_class_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-terminal-gap-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_terminal_gap_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-coverage-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_coverage_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-same-truth-hit",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_same_truth_hit:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-rows",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_one_ended_branch_risk_rescue_rows:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-truth-class-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_one_ended_branch_risk_rescue_truth_class_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-truth-class-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_truth_class_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-min-terminal-gap-improved",
                f"{args.mintx_component_read_terminal_mate_union_summary_min_terminal_gap_improved:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-candidate-truth-uncontained",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_candidate_truth_uncontained:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-truth-class-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_truth_class_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-terminal-gap-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_terminal_gap_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-candidate-truth-uncontained",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_candidate_truth_uncontained:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-truth-class-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_truth_class_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-terminal-gap-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_terminal_gap_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-coverage-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_coverage_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-changed-truth-hit",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_changed_truth_hit:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-rows",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_rows:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-truth-class-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_truth_class_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-terminal-gap-worsened",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_terminal_gap_worsened:.12g}",
                "--mintx-component-read-terminal-mate-union-summary-max-candidate-uncontained-novel",
                f"{args.mintx_component_read_terminal_mate_union_summary_max_candidate_uncontained_novel:.12g}",
            ]
        )
        if (
            args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_divergence_units
            is not None
        ):
            cmd.extend(
                [
                    "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-divergence-units",
                    f"{args.mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_divergence_units:.12g}",
                ]
            )
        optional_mate_union_summary_limits = [
            (
                args.mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_truth_class_worsened,
                "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-truth-class-worsened",
            ),
            (
                args.mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_coverage_worsened,
                "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-coverage-worsened",
            ),
            (
                args.mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_divergence_units,
                "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-divergence-units",
            ),
        ]
        for value, flag in optional_mate_union_summary_limits:
            if value is not None:
                cmd.extend([flag, f"{value:.12g}"])
        for mate_kind in args.mintx_component_read_terminal_mate_union_mate_kind:
            cmd.extend(
                [
                    "--mintx-component-read-terminal-mate-union-mate-kind",
                    mate_kind,
                ]
            )
        if args.mintx_component_read_terminal_mate_union_fasta_include_contained:
            cmd.append("--mintx-component-read-terminal-mate-union-fasta-include-contained")
        if args.mintx_component_read_terminal_mate_union_summary_require_recommendation:
            cmd.append(
                "--mintx-component-read-terminal-mate-union-summary-require-recommendation"
            )
        if (
            args.mintx_component_read_terminal_mate_union_summary_min_coverage_delta_median
            is not None
        ):
            cmd.extend(
                [
                    "--mintx-component-read-terminal-mate-union-summary-min-coverage-delta-median",
                    f"{args.mintx_component_read_terminal_mate_union_summary_min_coverage_delta_median:.12g}",
                ]
            )
        if (
            args.mintx_component_read_terminal_mate_union_summary_max_candidate_truth_uncontained
            is not None
        ):
            cmd.extend(
                [
                    "--mintx-component-read-terminal-mate-union-summary-max-candidate-truth-uncontained",
                    f"{args.mintx_component_read_terminal_mate_union_summary_max_candidate_truth_uncontained:.12g}",
                ]
            )
    boundary_sweep = boundary_join_candidate_sweep_value(args)
    if boundary_sweep:
        cmd.extend(["--mintx-component-boundary-join-candidate-sweep", boundary_sweep])
        boundary_thresholds = boundary_join_candidate_sweep_thresholds_value(args)
        if boundary_thresholds:
            cmd.extend(
                [
                    "--mintx-component-boundary-join-candidate-sweep-thresholds",
                    boundary_thresholds,
                ]
            )
        if args.mintx_component_boundary_join_candidate_sweep_observed:
            cmd.append("--mintx-component-boundary-join-candidate-sweep-observed")
    if args.mintx_component_prune_exact_delete_soft_normal_only:
        cmd.append("--mintx-component-prune-exact-delete-soft-normal-only")
    if args.mintx_output == "component":
        cmd.append("--mintx-component-paths")
    elif args.mintx_output == "paths":
        cmd.append("--mintx-paths")
    if args.read_remap:
        cmd.extend(
            [
                "--read-remap",
                "--read-remap-method",
                args.read_remap_method,
                "--bowtie2",
                args.bowtie2,
                "--bowtie2-build",
                args.bowtie2_build,
            ]
        )
    if args.per_transcript_details:
        cmd.append("--per-transcript-details")
    if args.per_record_details:
        cmd.append("--per-record-details")
    recall_summary = recall_failure_summary_value(args)
    recall_opportunity = recall_failure_opportunity_value(args)
    recall_opportunity_plan = recall_failure_opportunity_plan_value(args)
    if recall_summary:
        cmd.extend(["--recall-failure-summary", recall_summary])
    if recall_opportunity:
        cmd.extend(
            [
                "--recall-failure-opportunity-out",
                recall_opportunity,
            ]
        )
    if recall_opportunity_plan:
        cmd.extend(
            [
                "--recall-failure-opportunity-plan-out",
                recall_opportunity_plan,
            ]
        )
    for extra in args.compare_extra:
        cmd.extend(shlex.split(extra))
    if variant is not None:
        cmd.extend(variant.extra_args)
    return cmd


def ensure_compare_inputs(sim_prefix: Path) -> None:
    missing = [
        path
        for path in [
            sim_prefix.with_name(sim_prefix.name + "_1.fq"),
            sim_prefix.with_name(sim_prefix.name + "_2.fq"),
            sim_prefix.with_name(sim_prefix.name + ".transcripts.fa"),
        ]
        if not path.exists()
    ]
    if missing:
        formatted = ", ".join(str(path) for path in missing)
        raise SystemExit(
            f"compare inputs are missing: {formatted}. "
            "Run without --compare-only first, or point --outdir at a panel with prepared simulations."
        )


def recall_failure_summary_value(args: argparse.Namespace) -> str:
    if args.recall_failure_summary:
        return args.recall_failure_summary
    if (
        has_recall_failure_summary_delta_requirement(args)
        or has_partial_completion_plan_summary_request(args)
    ):
        return "auto"
    return ""


def recall_failure_opportunity_value(args: argparse.Namespace) -> str:
    if args.recall_failure_opportunity_out:
        return args.recall_failure_opportunity_out
    if (
        has_recall_failure_summary_delta_requirement(args)
        or has_partial_completion_plan_summary_request(args)
    ):
        return "auto"
    return ""


def recall_failure_opportunity_plan_value(args: argparse.Namespace) -> str:
    if args.recall_failure_opportunity_plan_out:
        return args.recall_failure_opportunity_plan_out
    if (
        has_recall_failure_summary_delta_requirement(args)
        or has_partial_completion_plan_summary_request(args)
    ):
        return "auto"
    return ""


def has_recall_failure_summary_delta_requirement(args: argparse.Namespace) -> bool:
    return any(
        delta_requirement_key(requirement).startswith("recall_failure_")
        for requirement in variant_delta_required_aggregate_summary_sum_deltas(args)
    )


def has_partial_completion_plan_summary_request(args: argparse.Namespace) -> bool:
    return bool(
        args.partial_completion_plan_summary_out
        or args.partial_completion_plan_summary_recommendation_out
        or args.variant_delta_filter_to_partial_completion_plan_recommendations
        or read_terminal_candidate_recommendations_filter_to_partial_completion_plan_recommendations(args)
        or args.read_terminal_mate_union_recommendations_filter_to_partial_completion_plan_recommendations
        or args.boundary_join_candidate_sweeps_filter_to_partial_completion_plan_recommendations
        or read_terminal_applied_replacement_signals_filter_to_partial_completion_plan_recommendations(args)
        or read_terminal_guard_effects_filter_to_partial_completion_plan_recommendations(args)
    )


def read_terminal_candidate_recommendations_filter_to_partial_completion_plan_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.read_terminal_candidate_recommendations_filter_to_partial_completion_plan_recommendations
        or args.read_terminal_extend_calibration_filter_to_partial_completion_plan_recommendations
    )


def read_terminal_applied_replacement_signals_filter_to_partial_completion_plan_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.read_terminal_applied_replacement_signals_filter_to_partial_completion_plan_recommendations
        or args.read_terminal_extend_calibration_filter_to_partial_completion_plan_recommendations
    )


def read_terminal_guard_effects_filter_to_partial_completion_plan_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.read_terminal_guard_effects_filter_to_partial_completion_plan_recommendations
        or args.read_terminal_extend_calibration_filter_to_partial_completion_plan_recommendations
    )


def read_terminal_candidate_summary_relation_guard_value(args: argparse.Namespace) -> str:
    relation_guard = (
        args.mintx_component_read_terminal_candidate_summary_recommendation_require_max_shared_path_relation
    )
    if relation_guard != "auto":
        return relation_guard
    if args.read_terminal_extend_calibration_filter_to_partial_completion_plan_recommendations:
        return DEFAULT_NEXT_BRANCH_READ_TERMINAL_CANDIDATE_RELATION_GUARD
    return "any"


def read_terminal_candidate_summary_value(args: argparse.Namespace) -> str:
    if args.mintx_component_read_terminal_candidate_summary:
        return args.mintx_component_read_terminal_candidate_summary
    if (
        args.read_terminal_candidate_recommendations_out
        or args.mintx_component_read_terminal_candidate_summary_gate_field
        or args.mintx_component_read_terminal_candidate_summary_compound_gate
        or read_terminal_candidate_summary_relation_guard_value(args) != "any"
    ):
        return "auto"
    return ""


def read_terminal_support_rejected_replay_value(args: argparse.Namespace) -> str:
    if args.mintx_component_read_terminal_support_rejected_replay:
        return args.mintx_component_read_terminal_support_rejected_replay
    if args.read_terminal_support_rejected_replay_recommendations_out:
        return "auto"
    return ""


def read_terminal_support_rejected_replay_status_values(
    args: argparse.Namespace,
) -> list[str]:
    if args.mintx_component_read_terminal_support_rejected_replay_status:
        return args.mintx_component_read_terminal_support_rejected_replay_status
    if args.read_terminal_support_rejected_replay_recommendations_out:
        return [DEFAULT_SUPPORT_REJECTED_REPLAY_STATUS]
    return []


def read_terminal_support_rejected_replay_novelty_status_values(
    args: argparse.Namespace,
) -> list[str]:
    if args.mintx_component_read_terminal_support_rejected_replay_novelty_status:
        return args.mintx_component_read_terminal_support_rejected_replay_novelty_status
    if args.read_terminal_support_rejected_replay_recommendations_out:
        return [DEFAULT_SUPPORT_REJECTED_REPLAY_NOVELTY_STATUS]
    return []


def read_terminal_support_rejected_replay_side_values(
    args: argparse.Namespace,
) -> list[str]:
    if args.mintx_component_read_terminal_support_rejected_replay_side:
        return args.mintx_component_read_terminal_support_rejected_replay_side
    if args.read_terminal_support_rejected_replay_recommendations_out:
        return [DEFAULT_SUPPORT_REJECTED_REPLAY_SIDE]
    return []


def read_terminal_applied_summary_value(args: argparse.Namespace) -> str:
    if args.mintx_component_read_terminal_applied_summary:
        return args.mintx_component_read_terminal_applied_summary
    if (
        has_read_terminal_applied_summary_delta_requirement(args)
        or has_read_terminal_applied_summary_report_sum_requirement(args)
        or args.read_terminal_applied_replacement_signals_out
        or args.read_terminal_guard_effects_out
    ):
        return "auto"
    return ""


def has_read_terminal_applied_summary_delta_requirement(
    args: argparse.Namespace,
) -> bool:
    return any(
        delta_requirement_key(requirement).startswith("read_terminal_applied_summary_")
        for requirement in variant_delta_required_aggregate_summary_sum_deltas(args)
    )


def has_read_terminal_applied_summary_report_sum_requirement(
    args: argparse.Namespace,
) -> bool:
    return has_report_sum_requirement_prefix(args, "read_terminal_applied_summary_")


def read_terminal_mate_union_summary_value(args: argparse.Namespace) -> str:
    if args.mintx_component_read_terminal_mate_union_summary:
        return args.mintx_component_read_terminal_mate_union_summary
    if (
        has_read_terminal_mate_union_summary_delta_requirement(args)
        or has_read_terminal_mate_union_summary_report_sum_requirement(args)
        or has_partial_completion_mate_union_followup_report_sum_requirement(args)
        or args.read_terminal_mate_union_recommendations_out
    ):
        return "auto"
    return ""


def has_partial_completion_mate_union_followup_report_sum_requirement(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.partial_completion_plan_summary_recommendation_required_report_sum == "next"
        and has_partial_completion_plan_summary_request(args)
        and partial_completion_family_may_be(args, "extend_then_stitch")
    )


def partial_completion_family_may_be(args: argparse.Namespace, family: str) -> bool:
    family_filters = set(args.partial_completion_plan_summary_family)
    if family_filters and family not in family_filters:
        return False
    stage_filters = set(args.partial_completion_plan_summary_next_recommendation_stage)
    if (
        stage_filters
        and partial_completion_family_next_stage(family) not in stage_filters
    ):
        return False
    bucket_filters = set(args.partial_completion_plan_summary_bucket)
    if not bucket_filters:
        return True
    return any(
        partial_completion_bucket_family(bucket) == family
        for bucket in bucket_filters
    )


def partial_completion_bucket_family(bucket: str) -> str:
    return {
        "terminal_extend": "extend",
        "terminal_extend_then_stitch": "extend_then_stitch",
        "stitch_bridge": "stitch_bridge",
        "kmer_ordering": "stitch_bridge",
        "low_coverage_expand": "expand",
        "no_hit_kmer_full": "recover_missing_kmer",
        "no_hit": "collect_evidence",
    }.get(bucket, "")


def partial_completion_family_next_stage(family: str) -> str:
    return {
        "extend": "read_terminal_candidate_recommendations",
        "extend_then_stitch": "read_terminal_mate_union_recommendations",
        "stitch_bridge": "boundary_join_candidate_sweeps",
    }.get(family, "")


def has_read_terminal_mate_union_summary_delta_requirement(
    args: argparse.Namespace,
) -> bool:
    return any(
        delta_requirement_key(requirement).startswith("read_terminal_mate_union_")
        for requirement in variant_delta_required_aggregate_summary_sum_deltas(args)
    )


def has_read_terminal_mate_union_summary_report_sum_requirement(
    args: argparse.Namespace,
) -> bool:
    return has_report_sum_requirement_prefix(args, "read_terminal_mate_union_")


def boundary_join_candidate_sweep_value(args: argparse.Namespace) -> str:
    if args.mintx_component_boundary_join_candidate_sweep:
        return args.mintx_component_boundary_join_candidate_sweep
    if (
        args.boundary_join_candidate_sweeps_out
        or args.mintx_component_boundary_join_candidate_sweep_thresholds
        or args.mintx_component_boundary_join_candidate_sweep_observed
    ):
        return "auto"
    return ""


def boundary_join_candidate_sweep_thresholds_value(args: argparse.Namespace) -> str:
    if args.mintx_component_boundary_join_candidate_sweep_thresholds:
        return args.mintx_component_boundary_join_candidate_sweep_thresholds
    return args.boundary_join_candidate_sweeps_thresholds or ""


def delta_requirement_key(requirement: str) -> str:
    for operator in ("<=", ">="):
        if operator in requirement:
            return requirement.split(operator, 1)[0].strip()
    return requirement.strip()


def has_report_sum_requirement_prefix(args: argparse.Namespace, prefix: str) -> bool:
    return any(
        report_sum_requirement_key(requirement).startswith(prefix)
        for requirement in report_sum_requirements(args)
    )


def report_sum_requirements(args: argparse.Namespace) -> list[str]:
    values = list(args.variant_summary_require_report_sum)
    values.extend(args.variant_summary_variant_require_report_sum)
    values.extend(variant_delta_required_new_report_sums(args))
    values.extend(compare_variant_plan_variant_required_report_sums(args.compare_variant_plan))
    return unique_nonempty(values)


def report_sum_requirement_key(requirement: str) -> str:
    value = requirement.split(":", 1)[1] if ":" in requirement else requirement
    return delta_requirement_key(value)


def run_stage(
    stage: str,
    cmd: list[str],
    command_rows: list[dict[str, str]],
    args: argparse.Namespace,
    spec: ReferenceSpec,
    scenario: str,
    seed: str,
    cwd: Path,
    compare_variant: str = "",
) -> None:
    skip = (
        (args.prepare_only and stage != "prepare")
        or (args.simulate_only and stage == "compare")
        or (args.compare_only and stage in {"prepare", "simulate"})
    )
    row = {
        "stage": stage,
        "panel_id": spec.label,
        "provider": spec.provider,
        "division": spec.division,
        "species": spec.species,
        "scenario": scenario,
        "seed": seed,
        "compare_variant": compare_variant,
        "cwd": str(cwd),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    cwd.mkdir(parents=True, exist_ok=True)
    print(f"[{stage}] {spec.label} {scenario} {seed}", file=sys.stderr)
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(f"{stage} failed for {spec.label} {scenario} seed={seed}")


def run_variant_summary(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.variant_summary_out:
        return
    cmd = build_variant_summary_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "variant_summary",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": args.variant_summary_baseline,
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(f"variant summary failed: {args.variant_summary_out}")


def build_variant_summary_cmd(outdir: Path, args: argparse.Namespace) -> list[str]:
    cmd = [
        sys.executable,
        str(VARIANT_SUMMARY_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.variant_summary_out),
        "--baseline-variant",
        args.variant_summary_baseline,
        "--quality-metric",
        args.variant_summary_quality_metric,
        "--precision-metric",
        args.variant_summary_precision_metric,
        "--uncontained-metric",
        args.variant_summary_uncontained_metric,
        "--max-quality-loss",
        str(args.variant_summary_max_quality_loss),
        "--max-precision-loss",
        str(args.variant_summary_max_precision_loss),
        "--max-uncontained-delta",
        str(args.variant_summary_max_uncontained_delta),
        "--max-seconds-ratio",
        str(args.variant_summary_max_seconds_ratio),
        "--max-rss-ratio",
        str(args.variant_summary_max_rss_ratio),
    ]
    for metric in args.variant_summary_metric:
        cmd.extend(["--metric", metric])
    for requirement in args.variant_summary_require_report_sum:
        cmd.extend(["--require-report-sum", requirement])
    for requirement in args.variant_summary_variant_require_report_sum:
        cmd.extend(["--variant-require-report-sum", requirement])
    for requirement in compare_variant_plan_variant_required_report_sums(args.compare_variant_plan):
        cmd.extend(["--variant-require-report-sum", requirement])
    if args.variant_summary_selection_metric:
        cmd.extend(["--selection-metric", args.variant_summary_selection_metric])
        cmd.extend(
            [
                "--selection-metric-direction",
                args.variant_summary_selection_metric_direction,
            ]
        )
        if args.variant_summary_min_selection_delta is not None:
            cmd.extend(
                [
                    "--min-selection-delta",
                    f"{args.variant_summary_min_selection_delta:.12g}",
                ]
            )
    if args.variant_summary_include_all_numeric:
        cmd.append("--include-all-numeric")
    if args.variant_summary_allow_incomplete_variants:
        cmd.append("--allow-incomplete-variants")
    return cmd


def run_swissprot_replay_recommendations(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.swissprot_replay_recommendations_out:
        return
    cmd = build_swissprot_replay_recommendations_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "swissprot_replay_recommendations",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "Swiss-Prot replay recommendation aggregation failed: "
            f"{args.swissprot_replay_recommendations_out}"
        )


def build_swissprot_replay_recommendations_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(SWISSPROT_REPLAY_RECOMMENDATIONS_SCRIPT),
        "--summary",
        f"panel={outdir / 'panel_summary.tsv'}",
        "--out",
        str(args.swissprot_replay_recommendations_out),
        "--tool",
        args.swissprot_replay_recommendations_tool,
        "--require-calibration-status",
        args.swissprot_replay_recommendations_require_calibration_status,
        "--group-by",
        args.swissprot_replay_recommendations_group_by,
        "--min-runs",
        f"{args.swissprot_replay_recommendations_min_runs:.12g}",
        "--min-input-rows",
        f"{args.swissprot_replay_recommendations_min_input_rows:.12g}",
        "--min-truth-supported-total",
        f"{args.swissprot_replay_recommendations_min_truth_supported_total:.12g}",
        "--min-truth-supported-recall",
        f"{args.swissprot_replay_recommendations_min_truth_supported_recall:.12g}",
        "--min-truth-uncontained-dropped",
        f"{args.swissprot_replay_recommendations_min_truth_uncontained_dropped:.12g}",
        "--min-truth-uncontained-drop-rate",
        f"{args.swissprot_replay_recommendations_min_truth_uncontained_drop_rate:.12g}",
        "--next-replay-baseline-variant",
        args.swissprot_replay_recommendations_next_replay_baseline_variant,
    ]
    if args.swissprot_replay_recommendations_next_replay_strict_delta_out:
        cmd.extend(
            [
                "--next-replay-strict-delta-out",
                str(args.swissprot_replay_recommendations_next_replay_strict_delta_out),
            ]
        )
    if args.swissprot_replay_recommendations_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.swissprot_replay_recommendations_recommendation_out),
            ]
        )
    if args.swissprot_replay_recommendations_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.swissprot_replay_recommendations_variant_plan_out),
            ]
        )
    if args.swissprot_replay_recommendations_next_replay_worklist_out:
        cmd.extend(
            [
                "--next-replay-worklist-out",
                str(args.swissprot_replay_recommendations_next_replay_worklist_out),
            ]
        )
        if args.swissprot_replay_recommendations_next_replay_worklist_omit_panel_args:
            cmd.append("--next-replay-worklist-omit-panel-args")
    for column in args.swissprot_replay_recommendations_group_column:
        cmd.extend(["--group-column", column])
    if args.swissprot_replay_recommendations_require_recommendation:
        cmd.append("--require-recommendation")
    return cmd


def run_partial_completion_plan_summary(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.partial_completion_plan_summary_out:
        return
    cmd = build_partial_completion_plan_summary_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "partial_completion_plan_summary",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            f"partial-completion plan aggregation failed: {args.partial_completion_plan_summary_out}"
        )


def build_partial_completion_plan_summary_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(PARTIAL_COMPLETION_PLAN_SUMMARY_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.partial_completion_plan_summary_out),
        "--tool",
        args.partial_completion_plan_summary_tool,
        "--group-by",
        args.partial_completion_plan_summary_group_by,
    ]
    if args.partial_completion_plan_summary_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.partial_completion_plan_summary_per_run_out),
            ]
        )
    if args.partial_completion_plan_summary_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.partial_completion_plan_summary_recommendation_out),
            ]
        )
    if args.partial_completion_plan_summary_next_branch_worklist_out:
        cmd.extend(
            [
                "--next-branch-worklist-out",
                str(args.partial_completion_plan_summary_next_branch_worklist_out),
            ]
        )
    for stage in args.partial_completion_plan_summary_next_branch_worklist_stage:
        cmd.extend(["--next-branch-worklist-stage", stage])
    for status in args.partial_completion_plan_summary_next_branch_worklist_status:
        cmd.extend(["--next-branch-worklist-status", status])
    max_order = args.partial_completion_plan_summary_next_branch_worklist_max_replay_order
    if max_order is not None:
        cmd.extend(["--next-branch-worklist-max-replay-order", f"{max_order:.12g}"])
    if args.partial_completion_plan_summary_recommendation_required_report_sum != "none":
        cmd.extend(
            [
                "--recommendation-required-report-sum",
                args.partial_completion_plan_summary_recommendation_required_report_sum,
            ]
        )
    for value in args.partial_completion_plan_summary_recommendation_required_eval_sum_delta:
        cmd.extend(["--recommendation-required-eval-sum-delta", value])
    gap_improvement = (
        args.partial_completion_plan_summary_recommendation_min_full_recovery_coverage_gap_improvement
    )
    if gap_improvement is not None:
        cmd.extend(
            [
                "--recommendation-min-full-recovery-coverage-gap-improvement",
                f"{gap_improvement:.12g}",
            ]
        )
    if args.partial_completion_plan_summary_recommendation_split_by_next_stage:
        cmd.append("--recommendation-split-by-next-stage")
    if args.boundary_join_candidate_sweeps_base_compare_arg:
        cmd.extend(
            [
                "--boundary-join-candidate-sweeps-base-compare-arg",
                args.boundary_join_candidate_sweeps_base_compare_arg,
            ]
        )
    cmd.extend(
        [
            "--post-prefix-graft-base-compare-arg",
            args.post_prefix_graft_base_compare_arg,
        ]
    )
    if args.post_prefix_graft_compare_variant:
        cmd.extend(
            [
                "--post-prefix-graft-compare-variant",
                args.post_prefix_graft_compare_variant,
            ]
        )
    cmd.extend(
        [
            "--post-prefix-graft-min-anchor-bases",
            str(args.post_prefix_graft_min_anchor_bases),
            "--post-prefix-graft-min-added-bases",
            str(args.post_prefix_graft_min_added_bases),
            "--post-prefix-graft-max-patches",
            str(args.post_prefix_graft_max_patches),
            "--post-prefix-graft-min-replaced-sources",
            str(args.post_prefix_graft_min_replaced_sources),
            "--post-prefix-graft-min-contained-records",
            str(args.post_prefix_graft_min_contained_records),
        ]
    )
    if args.post_prefix_graft_no_default_required_report_sum:
        cmd.append("--post-prefix-graft-no-default-required-report-sum")
    for value in args.post_prefix_graft_required_report_sum:
        cmd.extend(["--post-prefix-graft-required-report-sum", value])
    for value in args.post_prefix_graft_required_eval_sum_delta:
        cmd.extend(["--post-prefix-graft-required-eval-sum-delta", value])
    for value in args.post_prefix_graft_candidate_delta_gate:
        cmd.extend(["--post-prefix-graft-candidate-delta-gate", value])
    for value in args.post_prefix_graft_required_summary_sum_delta:
        cmd.extend(["--post-prefix-graft-required-summary-sum-delta", value])
    cmd.extend(
        [
            "--next-branch-min-runs",
            f"{args.partial_completion_plan_summary_next_branch_min_runs:.12g}",
            "--next-branch-min-input-rows",
            f"{args.partial_completion_plan_summary_next_branch_min_input_rows:.12g}",
            "--next-branch-read-terminal-candidate-relation-guard",
            args.partial_completion_plan_summary_next_branch_read_terminal_candidate_relation_guard,
        ]
    )
    for column in args.partial_completion_plan_summary_group_column:
        cmd.extend(["--group-column", column])
    for family in args.partial_completion_plan_summary_family:
        cmd.extend(["--completion-family", family])
    for bucket in args.partial_completion_plan_summary_bucket:
        cmd.extend(["--completion-bucket", bucket])
    for stage in args.partial_completion_plan_summary_next_recommendation_stage:
        cmd.extend(["--next-recommendation-stage", stage])
    cmd.extend(
        [
            "--min-runs",
            f"{args.partial_completion_plan_summary_min_runs:.12g}",
            "--min-input-rows",
            f"{args.partial_completion_plan_summary_min_input_rows:.12g}",
            "--min-transcripts",
            f"{args.partial_completion_plan_summary_min_transcripts:.12g}",
            "--min-high-coverage-partial-transcripts",
            f"{args.partial_completion_plan_summary_min_high_coverage_partial_transcripts:.12g}",
            "--min-near-full-partial-transcripts",
            f"{args.partial_completion_plan_summary_min_near_full_partial_transcripts:.12g}",
            "--min-full-kmer-transcripts",
            f"{args.partial_completion_plan_summary_min_full_kmer_transcripts:.12g}",
        ]
    )
    if args.partial_completion_plan_summary_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.partial_completion_plan_summary_require_recommendation
        or args.variant_delta_filter_to_partial_completion_plan_recommendations
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_post_prefix_graft_variant_plan(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.post_prefix_graft_variant_plan_out:
        return
    cmd = build_post_prefix_graft_variant_plan_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "post_prefix_graft_variant_plan",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": args.post_prefix_graft_compare_variant,
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "post-prefix graft variant-plan writing failed: "
            f"{args.post_prefix_graft_variant_plan_out}"
        )


def build_post_prefix_graft_variant_plan_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(POST_PREFIX_GRAFT_VARIANT_PLAN_SCRIPT),
        "--out",
        str(args.post_prefix_graft_variant_plan_out),
        f"--base-compare-arg={args.post_prefix_graft_base_compare_arg}",
        "--min-anchor-bases",
        str(args.post_prefix_graft_min_anchor_bases),
        "--min-added-bases",
        str(args.post_prefix_graft_min_added_bases),
        "--max-patches",
        str(args.post_prefix_graft_max_patches),
        "--min-replaced-sources",
        str(args.post_prefix_graft_min_replaced_sources),
        "--min-contained-records",
        str(args.post_prefix_graft_min_contained_records),
    ]
    if args.post_prefix_graft_compare_variant:
        cmd.extend(["--compare-variant", args.post_prefix_graft_compare_variant])
    recommendation_path = post_prefix_graft_variant_plan_recommendation_path(args)
    if recommendation_path:
        cmd.extend(["--recommendation-in", str(recommendation_path)])
        cmd.extend(
            [
                "--recommendation-next-stage",
                "read_terminal_candidate_recommendations",
            ]
        )
    if args.post_prefix_graft_variant_plan_require_recommendation:
        cmd.append("--require-recommendation")
    if args.post_prefix_graft_no_default_required_report_sum:
        cmd.append("--no-default-required-report-sum")
    for value in args.post_prefix_graft_required_report_sum:
        cmd.extend(["--required-report-sum", value])
    for value in args.post_prefix_graft_required_eval_sum_delta:
        cmd.extend(["--required-eval-sum-delta", value])
    for value in args.post_prefix_graft_candidate_delta_gate:
        cmd.extend(["--candidate-delta-gate", value])
    for value in args.post_prefix_graft_required_summary_sum_delta:
        cmd.extend(["--required-summary-sum-delta", value])
    return cmd


def run_read_terminal_candidate_recommendations(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.read_terminal_candidate_recommendations_out:
        return
    cmd = build_read_terminal_candidate_recommendations_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "read_terminal_candidate_recommendations",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "read-terminal candidate recommendation aggregation failed: "
            f"{args.read_terminal_candidate_recommendations_out}"
        )


def build_read_terminal_candidate_recommendations_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(READ_TERMINAL_CANDIDATE_RECOMMENDATIONS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.read_terminal_candidate_recommendations_out),
        "--tool",
        args.read_terminal_candidate_recommendations_tool,
        "--group-by",
        args.read_terminal_candidate_recommendations_group_by,
        "--min-runs",
        f"{args.read_terminal_candidate_recommendations_min_runs:.12g}",
        "--min-input-rows",
        f"{args.read_terminal_candidate_recommendations_min_input_rows:.12g}",
        "--min-truth-supported-total",
        f"{args.read_terminal_candidate_recommendations_min_truth_supported_total:.12g}",
        "--min-truth-supported-recall",
        f"{args.read_terminal_candidate_recommendations_min_truth_supported_recall:.12g}",
        "--min-truth-uncontained-dropped",
        f"{args.read_terminal_candidate_recommendations_min_truth_uncontained_dropped:.12g}",
        "--min-truth-uncontained-drop-rate",
        f"{args.read_terminal_candidate_recommendations_min_truth_uncontained_drop_rate:.12g}",
    ]
    if args.read_terminal_candidate_recommendations_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.read_terminal_candidate_recommendations_per_run_out),
            ]
        )
    if args.read_terminal_candidate_recommendations_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.read_terminal_candidate_recommendations_recommendation_out),
            ]
        )
    if args.read_terminal_candidate_recommendations_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.read_terminal_candidate_recommendations_variant_plan_out),
            ]
        )
    for column in args.read_terminal_candidate_recommendations_group_column:
        cmd.extend(["--group-column", column])
    if read_terminal_candidate_recommendations_filter_to_partial_completion_plan_recommendations(args):
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
                "--summary-filter-group-next-stage",
                "read_terminal_candidate_recommendations",
            ]
        )
    if args.read_terminal_candidate_recommendations_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.read_terminal_candidate_recommendations_require_recommendation
        or variant_delta_filter_to_read_terminal_candidate_recommendations(args)
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_read_terminal_support_rejected_replay_recommendations(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.read_terminal_support_rejected_replay_recommendations_out:
        return
    cmd = build_read_terminal_support_rejected_replay_recommendations_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "read_terminal_support_rejected_replay_recommendations",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "support-rejected replay recommendation aggregation failed: "
            f"{args.read_terminal_support_rejected_replay_recommendations_out}"
        )


def build_read_terminal_support_rejected_replay_recommendations_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(READ_TERMINAL_SUPPORT_REJECTED_REPLAY_RECOMMENDATIONS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.read_terminal_support_rejected_replay_recommendations_out),
        "--tool",
        args.read_terminal_support_rejected_replay_recommendations_tool,
        "--group-by",
        args.read_terminal_support_rejected_replay_recommendations_group_by,
        "--min-runs",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_runs:.12g}",
        "--min-input-rows",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_input_rows:.12g}",
        "--min-selected-rows",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_selected_rows:.12g}",
        "--min-selected-added-bases",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_selected_added_bases:.12g}",
        "--min-kmer-precision",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_kmer_precision:.12g}",
        "--max-uncontained-delta",
        f"{args.read_terminal_support_rejected_replay_recommendations_max_uncontained_delta:.12g}",
        "--max-uncontained-novel-kmer-contigs",
        f"{args.read_terminal_support_rejected_replay_recommendations_max_uncontained_novel_kmer_contigs:.12g}",
        "--min-kmer-recall-delta",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_kmer_recall_delta:.12g}",
        "--min-mean-transcript-coverage-delta",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_mean_transcript_coverage_delta:.12g}",
        "--min-kmer-improved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_kmer_improved_transcripts:.12g}",
        "--min-interval-improved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_interval_improved_transcripts:.12g}",
        "--min-terminal-gap-improved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_terminal_gap_improved_transcripts:.12g}",
        "--min-target-interval-improved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_target_interval_improved_transcripts:.12g}",
        "--min-target-terminal-gap-improved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_target_terminal_gap_improved_transcripts:.12g}",
        "--min-target-recovered-converted-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_target_recovered_converted_transcripts:.12g}",
        "--min-target-completion-bucket-resolved-transcripts",
        f"{args.read_terminal_support_rejected_replay_recommendations_min_target_completion_bucket_resolved_transcripts:.12g}",
    ]
    if (
        args.read_terminal_support_rejected_replay_recommendations_max_target_interval_worsened_transcripts
        is not None
    ):
        cmd.extend(
            [
                "--max-target-interval-worsened-transcripts",
                f"{args.read_terminal_support_rejected_replay_recommendations_max_target_interval_worsened_transcripts:.12g}",
            ]
        )
    if (
        args.read_terminal_support_rejected_replay_recommendations_max_target_terminal_gap_worsened_transcripts
        is not None
    ):
        cmd.extend(
            [
                "--max-target-terminal-gap-worsened-transcripts",
                f"{args.read_terminal_support_rejected_replay_recommendations_max_target_terminal_gap_worsened_transcripts:.12g}",
            ]
        )
    if args.read_terminal_support_rejected_replay_recommendations_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.read_terminal_support_rejected_replay_recommendations_per_run_out),
            ]
        )
    if args.read_terminal_support_rejected_replay_recommendations_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(
                    args.read_terminal_support_rejected_replay_recommendations_recommendation_out
                ),
            ]
        )
    if args.read_terminal_support_rejected_replay_recommendations_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(
                    args.read_terminal_support_rejected_replay_recommendations_variant_plan_out
                ),
            ]
        )
    for column in args.read_terminal_support_rejected_replay_recommendations_group_column:
        cmd.extend(["--group-column", column])
    for value in (
        args.read_terminal_support_rejected_replay_recommendations_required_eval_sum_delta
    ):
        cmd.extend(["--required-eval-sum-delta", value])
    for value in (
        args.read_terminal_support_rejected_replay_recommendations_candidate_delta_gate
    ):
        cmd.extend(["--candidate-delta-gate", value])
    for value in (
        args.read_terminal_support_rejected_replay_recommendations_required_summary_sum_delta
    ):
        cmd.extend(["--required-summary-sum-delta", value])
    for suffix in (
        args.read_terminal_support_rejected_replay_recommendations_variant_plan_compare_arg_suffix
    ):
        cmd.append(f"--variant-plan-compare-arg-suffix={suffix}")
    if args.read_terminal_support_rejected_replay_recommendations_no_variant_plan_as_assembly:
        cmd.append("--no-variant-plan-as-assembly")
    if args.read_terminal_support_rejected_replay_recommendations_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.read_terminal_support_rejected_replay_recommendations_require_recommendation
        or variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
            args
        )
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_read_terminal_mate_union_recommendations(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.read_terminal_mate_union_recommendations_out:
        return
    cmd = build_read_terminal_mate_union_recommendations_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "read_terminal_mate_union_recommendations",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "read-terminal mate-union recommendation aggregation failed: "
            f"{args.read_terminal_mate_union_recommendations_out}"
        )


def build_read_terminal_mate_union_recommendations_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(READ_TERMINAL_MATE_UNION_RECOMMENDATIONS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.read_terminal_mate_union_recommendations_out),
        "--tool",
        args.read_terminal_mate_union_recommendations_tool,
        "--group-by",
        args.read_terminal_mate_union_recommendations_group_by,
        "--min-runs",
        f"{args.read_terminal_mate_union_recommendations_min_runs:.12g}",
        "--min-input-rows",
        f"{args.read_terminal_mate_union_recommendations_min_input_rows:.12g}",
        "--min-recommended-runs",
        f"{args.read_terminal_mate_union_recommendations_min_recommended_runs:.12g}",
        "--max-rejected-runs",
        f"{args.read_terminal_mate_union_recommendations_max_rejected_runs:.12g}",
        "--min-rows",
        f"{args.read_terminal_mate_union_recommendations_min_rows:.12g}",
        "--min-candidate-truth-evaluated",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_truth_evaluated:.12g}",
        "--min-candidate-truth-supported",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_truth_supported:.12g}",
        "--min-candidate-contains-truth",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_contains_truth:.12g}",
        "--min-candidate-contains-component-records",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_contains_component_records:.12g}",
        "--min-candidate-contains-extra-component-records",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_contains_extra_component_records:.12g}",
        "--min-candidate-contains-extra-anchor-score",
        f"{args.read_terminal_mate_union_recommendations_min_candidate_contains_extra_anchor_score:.12g}",
        "--min-extra-terminal-path-candidate-truth-supported",
        f"{args.read_terminal_mate_union_recommendations_min_extra_terminal_path_candidate_truth_supported:.12g}",
        "--min-extra-terminal-path-truth-class-improved",
        f"{args.read_terminal_mate_union_recommendations_min_extra_terminal_path_truth_class_improved:.12g}",
        "--min-extra-terminal-path-terminal-gap-improved",
        f"{args.read_terminal_mate_union_recommendations_min_extra_terminal_path_terminal_gap_improved:.12g}",
        "--min-extra-one-ended-path-candidate-truth-supported",
        f"{args.read_terminal_mate_union_recommendations_min_extra_one_ended_path_candidate_truth_supported:.12g}",
        "--min-extra-one-ended-path-truth-class-improved",
        f"{args.read_terminal_mate_union_recommendations_min_extra_one_ended_path_truth_class_improved:.12g}",
        "--min-extra-one-ended-path-terminal-gap-improved",
        f"{args.read_terminal_mate_union_recommendations_min_extra_one_ended_path_terminal_gap_improved:.12g}",
        "--min-extra-one-ended-path-coverage-improved",
        f"{args.read_terminal_mate_union_recommendations_min_extra_one_ended_path_coverage_improved:.12g}",
        "--min-extra-one-ended-path-same-truth-hit",
        f"{args.read_terminal_mate_union_recommendations_min_extra_one_ended_path_same_truth_hit:.12g}",
        "--min-one-ended-branch-risk-rescue-rows",
        f"{args.read_terminal_mate_union_recommendations_min_one_ended_branch_risk_rescue_rows:.12g}",
        "--min-one-ended-branch-risk-rescue-truth-class-improved",
        f"{args.read_terminal_mate_union_recommendations_min_one_ended_branch_risk_rescue_truth_class_improved:.12g}",
        "--min-truth-class-improved",
        f"{args.read_terminal_mate_union_recommendations_min_truth_class_improved:.12g}",
        "--min-terminal-gap-improved",
        f"{args.read_terminal_mate_union_recommendations_min_terminal_gap_improved:.12g}",
        "--max-extra-terminal-path-candidate-truth-uncontained",
        f"{args.read_terminal_mate_union_recommendations_max_extra_terminal_path_candidate_truth_uncontained:.12g}",
        "--max-extra-terminal-path-truth-class-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_extra_terminal_path_truth_class_worsened:.12g}",
        "--max-extra-terminal-path-terminal-gap-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_extra_terminal_path_terminal_gap_worsened:.12g}",
        "--max-extra-one-ended-path-candidate-truth-uncontained",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_candidate_truth_uncontained:.12g}",
        "--max-extra-one-ended-path-truth-class-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_truth_class_worsened:.12g}",
        "--max-extra-one-ended-path-terminal-gap-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_terminal_gap_worsened:.12g}",
        "--max-extra-one-ended-path-coverage-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_coverage_worsened:.12g}",
        "--max-extra-one-ended-path-changed-truth-hit",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_changed_truth_hit:.12g}",
        "--max-extra-one-ended-path-branch-risk-rows",
        f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_branch_risk_rows:.12g}",
        "--max-truth-class-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_truth_class_worsened:.12g}",
        "--max-terminal-gap-worsened",
        f"{args.read_terminal_mate_union_recommendations_max_terminal_gap_worsened:.12g}",
        "--max-candidate-uncontained-novel",
        f"{args.read_terminal_mate_union_recommendations_max_candidate_uncontained_novel:.12g}",
    ]
    if (
        args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_branch_risk_divergence_units
        is not None
    ):
        cmd.extend(
            [
                "--max-extra-one-ended-path-branch-risk-divergence-units",
                f"{args.read_terminal_mate_union_recommendations_max_extra_one_ended_path_branch_risk_divergence_units:.12g}",
            ]
        )
    optional_recommendation_limits = [
        (
            args.read_terminal_mate_union_recommendations_max_one_ended_branch_risk_rescue_truth_class_worsened,
            "--max-one-ended-branch-risk-rescue-truth-class-worsened",
        ),
        (
            args.read_terminal_mate_union_recommendations_max_one_ended_branch_risk_rescue_coverage_worsened,
            "--max-one-ended-branch-risk-rescue-coverage-worsened",
        ),
        (
            args.read_terminal_mate_union_recommendations_max_one_ended_branch_risk_rescue_divergence_units,
            "--max-one-ended-branch-risk-rescue-divergence-units",
        ),
    ]
    for value, flag in optional_recommendation_limits:
        if value is not None:
            cmd.extend([flag, f"{value:.12g}"])
    if args.read_terminal_mate_union_recommendations_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.read_terminal_mate_union_recommendations_per_run_out),
            ]
        )
    if args.read_terminal_mate_union_recommendations_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.read_terminal_mate_union_recommendations_recommendation_out),
            ]
        )
    if args.read_terminal_mate_union_recommendations_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.read_terminal_mate_union_recommendations_variant_plan_out),
            ]
        )
    if args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay:
        cmd.extend(
            [
                "--variant-plan-rescue-replay",
                "--variant-plan-rescue-replay-select",
                args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_select,
                "--variant-plan-rescue-replay-base-assembly",
                args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_base_assembly,
            ]
        )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_as_assembly
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-as-assembly",
                    "--variant-plan-rescue-replay-as-assembly-gate",
                    args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_as_assembly_gate,
                ]
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_appended_candidates
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-stitch-appended-candidates",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-min-overlap",
                    str(
                        args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_appended_candidates_min_overlap
                    ),
                ]
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_records
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-stitch-input-assembly-records",
                    "--variant-plan-rescue-replay-stitch-input-assembly-records-min-overlap",
                    str(
                        args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_records_min_overlap
                    ),
                ]
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates",
                    "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-overlap",
                    str(
                        args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_overlap
                    ),
                    "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
                    f"{args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_mean_cov:.12g}",
                    "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
                    f"{args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_bridge_support_sum:.12g}",
                ]
            )
            for status in (
                args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_input_assembly_read_terminal_candidates_status
            ):
                cmd.extend(
                    [
                        "--variant-plan-rescue-replay-stitch-input-assembly-read-terminal-candidates-status",
                        status,
                    ]
                )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_appended_candidates_with_assembly_records
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records",
                    "--variant-plan-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
                    str(
                        args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_appended_candidates_with_assembly_records_min_overlap
                    ),
                ]
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_stitch_appended_candidates_with_component_path_records
        ):
            cmd.append(
                "--variant-plan-rescue-replay-stitch-appended-candidates-with-component-path-records"
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_drop_contained_output_records
        ):
            cmd.append("--variant-plan-rescue-replay-drop-contained-output-records")
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_min_candidate_contains_component_records
            is not None
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-min-candidate-contains-component-records",
                    f"{args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_min_candidate_contains_component_records:.12g}",
                ]
            )
        if (
            args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_min_candidate_contains_extra_component_records
            is not None
        ):
            cmd.extend(
                [
                    "--variant-plan-rescue-replay-min-candidate-contains-extra-component-records",
                    f"{args.read_terminal_mate_union_recommendations_variant_plan_rescue_replay_min_candidate_contains_extra_component_records:.12g}",
                ]
            )
    for column in args.read_terminal_mate_union_recommendations_group_column:
        cmd.extend(["--group-column", column])
    if (
        args.read_terminal_mate_union_recommendations_filter_to_partial_completion_plan_recommendations
    ):
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
                "--summary-filter-group-next-stage",
                "read_terminal_mate_union_recommendations",
            ]
        )
    if args.read_terminal_mate_union_recommendations_min_coverage_delta_median is not None:
        cmd.extend(
            [
                "--min-coverage-delta-median",
                f"{args.read_terminal_mate_union_recommendations_min_coverage_delta_median:.12g}",
            ]
        )
    if (
        args.read_terminal_mate_union_recommendations_max_candidate_truth_uncontained
        is not None
    ):
        cmd.extend(
            [
                "--max-candidate-truth-uncontained",
                f"{args.read_terminal_mate_union_recommendations_max_candidate_truth_uncontained:.12g}",
            ]
        )
    if args.read_terminal_mate_union_recommendations_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.read_terminal_mate_union_recommendations_require_recommendation
        or args.variant_delta_filter_to_read_terminal_mate_union_recommendations
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_read_terminal_applied_replacement_signals(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.read_terminal_applied_replacement_signals_out:
        return
    cmd = build_read_terminal_applied_replacement_signals_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "read_terminal_applied_replacement_signals",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "read-terminal applied replacement signal aggregation failed: "
            f"{args.read_terminal_applied_replacement_signals_out}"
        )


def build_read_terminal_applied_replacement_signals_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(READ_TERMINAL_APPLIED_REPLACEMENT_SIGNALS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.read_terminal_applied_replacement_signals_out),
        "--tool",
        args.read_terminal_applied_replacement_signals_tool,
        "--group-by",
        args.read_terminal_applied_replacement_signals_group_by,
        "--min-runs",
        f"{args.read_terminal_applied_replacement_signals_min_runs:.12g}",
        "--min-input-rows",
        f"{args.read_terminal_applied_replacement_signals_min_input_rows:.12g}",
        "--min-final-step-rows",
        f"{args.read_terminal_applied_replacement_signals_min_final_step_rows:.12g}",
        "--min-truth-evaluated",
        f"{args.read_terminal_applied_replacement_signals_min_truth_evaluated:.12g}",
        "--min-truth-supported",
        f"{args.read_terminal_applied_replacement_signals_min_truth_supported:.12g}",
        "--min-truth-contained",
        f"{args.read_terminal_applied_replacement_signals_min_truth_contained:.12g}",
        "--min-contains-truth",
        f"{args.read_terminal_applied_replacement_signals_min_contains_truth:.12g}",
        "--max-truth-uncontained-novel",
        f"{args.read_terminal_applied_replacement_signals_max_truth_uncontained_novel:.12g}",
    ]
    if args.read_terminal_applied_replacement_signals_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.read_terminal_applied_replacement_signals_per_run_out),
            ]
        )
    if args.read_terminal_applied_replacement_signals_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.read_terminal_applied_replacement_signals_recommendation_out),
            ]
        )
    if args.read_terminal_applied_replacement_signals_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.read_terminal_applied_replacement_signals_variant_plan_out),
            ]
        )
    for column in args.read_terminal_applied_replacement_signals_group_column:
        cmd.extend(["--group-column", column])
    if read_terminal_applied_replacement_signals_filter_to_partial_completion_plan_recommendations(args):
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
                "--summary-filter-group-next-stage",
                "read_terminal_candidate_recommendations",
            ]
        )
    for signal in args.read_terminal_applied_replacement_signals_signal:
        cmd.extend(["--signal", signal])
    optional_thresholds = [
        (
            "--min-truth-supported-rate",
            args.read_terminal_applied_replacement_signals_min_truth_supported_rate,
        ),
        (
            "--min-contains-truth-rate",
            args.read_terminal_applied_replacement_signals_min_contains_truth_rate,
        ),
        (
            "--max-truth-uncontained",
            args.read_terminal_applied_replacement_signals_max_truth_uncontained,
        ),
        (
            "--max-truth-uncontained-rate",
            args.read_terminal_applied_replacement_signals_max_truth_uncontained_rate,
        ),
    ]
    for flag, value in optional_thresholds:
        if value is not None:
            cmd.extend([flag, f"{value:.12g}"])
    if args.read_terminal_applied_replacement_signals_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.read_terminal_applied_replacement_signals_require_recommendation
        or variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(args)
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_boundary_join_candidate_sweeps(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.boundary_join_candidate_sweeps_out:
        return
    cmd = build_boundary_join_candidate_sweeps_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "boundary_join_candidate_sweeps",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            f"boundary-join candidate sweep aggregation failed: {args.boundary_join_candidate_sweeps_out}"
        )


def build_boundary_join_candidate_sweeps_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(BOUNDARY_JOIN_CANDIDATE_SWEEPS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.boundary_join_candidate_sweeps_out),
        "--group-by",
        args.boundary_join_candidate_sweeps_group_by,
        "--compare-variant-prefix",
        args.boundary_join_candidate_sweeps_compare_variant_prefix,
    ]
    if args.boundary_join_candidate_sweeps_per_run_out:
        cmd.extend(
            [
                "--per-run-out",
                str(args.boundary_join_candidate_sweeps_per_run_out),
            ]
        )
    if args.boundary_join_candidate_sweeps_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.boundary_join_candidate_sweeps_recommendation_out),
            ]
        )
    if args.boundary_join_candidate_sweeps_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.boundary_join_candidate_sweeps_variant_plan_out),
            ]
        )
    if args.boundary_join_candidate_sweeps_base_compare_arg:
        cmd.extend(
            [
                "--base-compare-arg",
                args.boundary_join_candidate_sweeps_base_compare_arg,
            ]
        )
    for column in args.boundary_join_candidate_sweeps_group_column:
        cmd.extend(["--group-column", column])
    if (
        args.boundary_join_candidate_sweeps_filter_to_partial_completion_plan_recommendations
    ):
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
                "--summary-filter-group-next-stage",
                "boundary_join_candidate_sweeps",
            ]
        )
    for threshold in args.boundary_join_candidate_sweeps_threshold:
        cmd.extend(["--threshold", threshold])
    if args.boundary_join_candidate_sweeps_thresholds:
        cmd.extend(["--thresholds", args.boundary_join_candidate_sweeps_thresholds])
    cmd.extend(
        [
            "--min-positive-recall",
            f"{args.boundary_join_candidate_sweeps_min_positive_recall:.12g}",
            "--min-truth-supported-recall",
            f"{args.boundary_join_candidate_sweeps_min_truth_supported_recall:.12g}",
            "--min-truth-contained-recall",
            f"{args.boundary_join_candidate_sweeps_min_truth_contained_recall:.12g}",
            "--min-records",
            f"{args.boundary_join_candidate_sweeps_min_records:.12g}",
            "--min-runs",
            f"{args.boundary_join_candidate_sweeps_min_runs:.12g}",
            "--min-input-rows",
            f"{args.boundary_join_candidate_sweeps_min_input_rows:.12g}",
            "--min-truth-supported-records",
            f"{args.boundary_join_candidate_sweeps_min_truth_supported_records:.12g}",
            "--min-truth-uncontained-records",
            f"{args.boundary_join_candidate_sweeps_min_truth_uncontained_records:.12g}",
            "--min-consolidating-records",
            f"{args.boundary_join_candidate_sweeps_min_consolidating_records:.12g}",
            "--min-kept-consolidating-records",
            f"{args.boundary_join_candidate_sweeps_min_kept_consolidating_records:.12g}",
            "--min-truth-supported-consolidating-records",
            f"{args.boundary_join_candidate_sweeps_min_truth_supported_consolidating_records:.12g}",
            "--min-existing-container-records",
            f"{args.boundary_join_candidate_sweeps_min_existing_container_records:.12g}",
            "--min-existing-container-same-component-records",
            f"{args.boundary_join_candidate_sweeps_min_existing_container_same_component_records:.12g}",
            "--min-existing-container-exact-records",
            f"{args.boundary_join_candidate_sweeps_min_existing_container_exact_records:.12g}",
        ]
    )
    if args.boundary_join_candidate_sweeps_recommend:
        cmd.append("--recommend")
    if args.boundary_join_candidate_sweeps_fail_on_missing:
        cmd.append("--fail-on-missing")
    if (
        args.boundary_join_candidate_sweeps_require_recommendation
        or args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations
    ):
        cmd.append("--require-recommendation")
    return cmd


def run_read_terminal_guard_effects(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.read_terminal_guard_effects_out:
        return
    cmd = build_read_terminal_guard_effects_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "read_terminal_guard_effects",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": "",
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            f"read-terminal guard-effects aggregation failed: {args.read_terminal_guard_effects_out}"
        )


def build_read_terminal_guard_effects_cmd(
    outdir: Path,
    args: argparse.Namespace,
) -> list[str]:
    cmd = [
        sys.executable,
        str(READ_TERMINAL_GUARD_EFFECTS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--out",
        str(args.read_terminal_guard_effects_out),
        "--tool",
        args.read_terminal_guard_effects_tool,
        "--group-by",
        args.read_terminal_guard_effects_group_by,
    ]
    if args.read_terminal_guard_effects_per_run_out:
        cmd.extend(["--per-run-out", str(args.read_terminal_guard_effects_per_run_out)])
    if args.read_terminal_guard_effects_recommendation_out:
        cmd.extend(
            [
                "--recommendation-out",
                str(args.read_terminal_guard_effects_recommendation_out),
            ]
        )
    if args.read_terminal_guard_effects_single_recommendation_out:
        cmd.extend(
            [
                "--single-recommendation-out",
                str(args.read_terminal_guard_effects_single_recommendation_out),
            ]
        )
    if args.read_terminal_guard_effects_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.read_terminal_guard_effects_variant_plan_out),
            ]
        )
    for column in args.read_terminal_guard_effects_group_column:
        cmd.extend(["--group-column", column])
    if read_terminal_guard_effects_filter_to_partial_completion_plan_recommendations(args):
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
                "--summary-filter-group-next-stage",
                "read_terminal_candidate_recommendations",
            ]
        )
    for guard in args.read_terminal_guard_effects_guard:
        cmd.extend(["--guard", guard])
    if args.read_terminal_guard_effects_recommend:
        cmd.append("--recommend")
    if (
        args.read_terminal_guard_effects_require_recommendation
        or variant_delta_filter_to_read_terminal_guard_effects_recommendations(args)
    ):
        cmd.append("--require-recommendation")
    if args.read_terminal_guard_effects_require_single_recommendation:
        cmd.append("--require-single-recommendation")
    threshold_args = [
        (
            "--min-input-rows",
            args.read_terminal_guard_effects_min_input_rows,
        ),
        (
            "--min-truth-supported-retention",
            args.read_terminal_guard_effects_min_truth_supported_retention,
        ),
        (
            "--min-truth-contained-retention",
            args.read_terminal_guard_effects_min_truth_contained_retention,
        ),
        (
            "--min-contains-truth-retention",
            args.read_terminal_guard_effects_min_contains_truth_retention,
        ),
        (
            "--min-effective-reject-rows",
            args.read_terminal_guard_effects_min_effective_reject_rows,
        ),
        (
            "--min-truth-uncontained-reject-rows",
            args.read_terminal_guard_effects_min_truth_uncontained_reject_rows,
        ),
        (
            "--min-truth-uncontained-reject-fraction",
            args.read_terminal_guard_effects_min_truth_uncontained_reject_fraction,
        ),
    ]
    for flag, value in threshold_args:
        if value is not None:
            cmd.extend([flag, str(value)])
    if args.read_terminal_guard_effects_fail_on_missing:
        cmd.append("--fail-on-missing")
    return cmd


def run_variant_delta_validation(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.variant_delta_out:
        return
    cmd = build_variant_delta_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "variant_delta",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": (
            f"{variant_delta_base_label(args)}->{variant_delta_new_label(args)}"
        ),
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "variant delta validation failed: "
            f"{variant_delta_base_label(args)}->{variant_delta_new_label(args)}"
        )


def run_variant_report_sum_groups(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.variant_delta_report_sum_groups_out:
        return
    cmd = build_variant_report_sum_groups_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "variant_report_sum_groups",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": variant_delta_new_label(args),
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            f"variant report-sum group discovery failed: {variant_delta_new_label(args)}"
        )


def run_variant_delta_compare_groups(
    outdir: Path,
    args: argparse.Namespace,
    command_rows: list[dict[str, str]],
) -> None:
    if not args.variant_delta_compare_groups_out:
        return
    cmd = build_variant_delta_compare_groups_cmd(outdir, args)
    skip = args.prepare_only or args.simulate_only
    row = {
        "stage": "variant_delta_compare_groups",
        "panel_id": "",
        "provider": "",
        "division": "",
        "species": "",
        "scenario": "",
        "seed": "",
        "compare_variant": (
            f"{variant_delta_base_label(args)}->{variant_delta_new_label(args)}"
        ),
        "cwd": str(outdir),
        "status": "skipped" if skip else "dry_run" if args.dry_run else "pending",
        "command": shlex.join(cmd),
    }
    command_rows.append(row)
    if skip or args.dry_run:
        return
    result = subprocess.run(cmd)
    row["returncode"] = str(result.returncode)
    row["status"] = "ok" if result.returncode == 0 else "failed"
    if result.returncode != 0:
        raise SystemExit(
            "variant compare-group discovery failed: "
            f"{variant_delta_base_label(args)}->{variant_delta_new_label(args)}"
        )


def build_variant_report_sum_groups_cmd(outdir: Path, args: argparse.Namespace) -> list[str]:
    cmd = [
        sys.executable,
        str(REPORT_SUM_GROUPS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--filter",
        f"tool={args.variant_delta_tool}",
        "--filter",
        f"compare_variant={variant_delta_new_label(args)}",
        "--filter",
        "status=ok",
        "--out",
        str(args.variant_delta_report_sum_groups_out),
    ]
    for item in args.variant_delta_summary_filter:
        cmd.extend(["--filter", item])
    for item in args.variant_delta_report_sum_filter:
        cmd.extend(["--filter", item])
    for key in args.variant_delta_report_sum_group_by or DEFAULT_VARIANT_REPORT_SUM_GROUPS:
        cmd.extend(["--group-by", key])
    for requirement in variant_delta_required_new_report_sums(args):
        cmd.extend(["--require-sum", requirement])
    if args.variant_delta_report_sum_require_passing_group:
        cmd.append("--require-passing-group")
    if args.variant_delta_filter_to_report_sum_passing_groups:
        cmd.append("--passing-only")
    return cmd


def build_variant_delta_compare_groups_cmd(outdir: Path, args: argparse.Namespace) -> list[str]:
    cmd = [
        sys.executable,
        str(COMPARE_VARIANT_DELTA_GROUPS_SCRIPT),
        "--summary",
        str(outdir / "panel_summary.tsv"),
        "--baseline-variant",
        variant_delta_base_label(args),
        "--candidate-variant",
        variant_delta_new_label(args),
        "--filter",
        f"tool={args.variant_delta_tool}",
        "--filter",
        "status=ok",
        "--out",
        str(args.variant_delta_compare_groups_out),
    ]
    for item in args.variant_delta_summary_filter:
        cmd.extend(["--filter", item])
    for item in args.variant_delta_compare_group_filter:
        cmd.extend(["--filter", item])
    for key in args.variant_delta_compare_group_by or DEFAULT_VARIANT_REPORT_SUM_GROUPS:
        cmd.extend(["--group-by", key])
    pair_keys = (
        args.variant_delta_compare_group_pair_key
        or args.variant_delta_summary_key
        or DEFAULT_VARIANT_DELTA_KEYS
    )
    for key in pair_keys:
        cmd.extend(["--pair-key", key])
    for requirement in variant_delta_required_new_report_sums(args):
        cmd.extend(["--require-report-sum", requirement])
    for requirement in variant_delta_required_aggregate_eval_sum_deltas(args):
        cmd.extend(["--require-eval-sum-delta", requirement])
    for requirement in variant_delta_required_aggregate_summary_sum_deltas(args):
        cmd.extend(["--require-summary-sum-delta", requirement])
    if args.variant_delta_compare_group_require_passing_group:
        cmd.append("--require-passing-group")
    if args.variant_delta_filter_to_compare_passing_groups:
        cmd.append("--passing-only")
    return cmd


def build_variant_delta_cmd(outdir: Path, args: argparse.Namespace) -> list[str]:
    summary = outdir / "panel_summary.tsv"
    cmd = [
        sys.executable,
        str(DELTA_SCRIPT),
        "--base-summary",
        str(summary),
        "--new-summary",
        str(summary),
        "--summary-filter",
        f"tool={args.variant_delta_tool}",
        "--base-summary-filter",
        f"compare_variant={variant_delta_base_label(args)}",
        "--new-summary-filter",
        f"compare_variant={variant_delta_new_label(args)}",
        "--out",
        str(args.variant_delta_out),
    ]
    for item in args.variant_delta_summary_filter:
        cmd.extend(["--summary-filter", item])
    for key in args.variant_delta_summary_key or DEFAULT_VARIANT_DELTA_KEYS:
        cmd.extend(["--summary-key", key])
    for metric in args.variant_delta_require_eval_nonnegative or DEFAULT_VARIANT_DELTA_NONNEGATIVE:
        cmd.extend(["--require-eval-nonnegative", metric])
    for metric in args.variant_delta_require_eval_nonincreasing or DEFAULT_VARIANT_DELTA_NONINCREASING:
        cmd.extend(["--require-eval-nonincreasing", metric])
    for requirement in args.variant_delta_require_new_report:
        cmd.extend(["--require-new-report", requirement])
    for requirement in variant_delta_required_new_report_sums(args):
        cmd.extend(["--require-new-report-sum", requirement])
    for requirement in variant_delta_required_aggregate_eval_sum_deltas(args):
        cmd.extend(["--require-aggregate-eval-sum-delta", requirement])
    for requirement in variant_delta_required_aggregate_summary_sum_deltas(args):
        cmd.extend(["--require-aggregate-summary-sum-delta", requirement])
    if args.variant_delta_filter_to_report_sum_passing_groups:
        cmd.extend(
            ["--summary-filter-groups", str(args.variant_delta_report_sum_groups_out)]
        )
    if args.variant_delta_filter_to_compare_passing_groups:
        cmd.extend(
            ["--summary-filter-groups", str(args.variant_delta_compare_groups_out)]
        )
    for groups_path in args.variant_delta_summary_filter_groups:
        cmd.extend(["--summary-filter-groups", str(groups_path)])
    if args.variant_delta_filter_to_partial_completion_plan_recommendations:
        groups_path = partial_completion_plan_summary_recommendation_groups_path(args)
        cmd.extend(
            [
                "--summary-filter-groups",
                str(groups_path),
            ]
        )
    next_stage = variant_delta_summary_filter_group_next_stage(args)
    if next_stage:
        cmd.extend(
            [
                "--summary-filter-group-next-stage",
                next_stage,
            ]
        )
    compare_variant = variant_delta_summary_filter_group_compare_variant(args)
    if compare_variant:
        cmd.extend(
            [
                "--summary-filter-group-compare-variant",
                compare_variant,
            ]
        )
    if (
        args.variant_delta_require_summary_filter_group_candidate_delta_gates
        or args.variant_delta_require_partial_completion_candidate_delta_gates
        or (
            args.variant_delta_filter_to_compare_passing_groups
            and variant_delta_required_aggregate_summary_sum_deltas(args)
        )
    ):
        cmd.append("--require-summary-filter-group-candidate-delta-gates")
    if variant_delta_filter_to_read_terminal_candidate_recommendations(args):
        cmd.extend(
            [
                "--summary-filter-groups",
                str(args.read_terminal_candidate_recommendations_recommendation_out),
            ]
        )
    if args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations:
        cmd.extend(
            [
                "--summary-filter-groups",
                str(args.boundary_join_candidate_sweeps_recommendation_out),
            ]
        )
    if args.variant_delta_filter_to_read_terminal_mate_union_recommendations:
        cmd.extend(
            [
                "--summary-filter-groups",
                str(args.read_terminal_mate_union_recommendations_recommendation_out),
            ]
        )
    if variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(args):
        cmd.extend(
            [
                "--summary-filter-groups",
                str(args.read_terminal_applied_replacement_signals_recommendation_out),
            ]
        )
    if variant_delta_filter_to_read_terminal_guard_effects_recommendations(args):
        cmd.extend(
            [
                "--summary-filter-groups",
                str(args.read_terminal_guard_effects_recommendation_out),
            ]
        )
    if variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
        args
    ):
        cmd.extend(
            [
                "--summary-filter-groups",
                str(
                    args.read_terminal_support_rejected_replay_recommendations_recommendation_out
                ),
            ]
        )
    return cmd


def variant_delta_required_new_report_sums(args: argparse.Namespace) -> list[str]:
    values = list(args.variant_delta_require_new_report_sum)
    values.extend(
        compare_variant_plan_required_column_values(
            args.compare_variant_plan,
            variant_delta_new_label(args),
            "required_report_sum",
        )
    )
    return unique_nonempty(values)


def variant_delta_summary_filter_group_next_stage(args: argparse.Namespace) -> str:
    if args.variant_delta_summary_filter_group_next_stage:
        return args.variant_delta_summary_filter_group_next_stage
    if args.variant_delta_filter_to_partial_completion_plan_recommendations:
        partial_stages = partial_completion_summary_filter_next_stages(args)
        if len(partial_stages) == 1:
            return next(iter(partial_stages))
        if partial_stages:
            return ""
    downstream_stages = variant_delta_recommendation_filter_next_stages(args)
    if len(downstream_stages) == 1:
        return next(iter(downstream_stages))
    if not args.variant_delta_filter_to_partial_completion_plan_recommendations:
        return ""
    input_stages = partial_completion_recommendation_input_next_stages(args)
    if len(input_stages) == 1:
        return next(iter(input_stages))
    return ""


def variant_delta_summary_filter_group_compare_variant(args: argparse.Namespace) -> str:
    if args.variant_delta_summary_filter_group_compare_variant:
        return args.variant_delta_summary_filter_group_compare_variant
    if args.variant_delta_new and variant_delta_recommendation_filter_next_stages(args):
        return variant_delta_new_label(args)
    if args.variant_delta_new and variant_delta_summary_filter_groups_have_compare_variant(
        args
    ):
        return variant_delta_new_label(args)
    return ""


def variant_delta_summary_filter_groups_have_compare_variant(
    args: argparse.Namespace,
) -> bool:
    next_stage = variant_delta_summary_filter_group_next_stage(args)
    for path in args.variant_delta_summary_filter_groups:
        if not path.exists():
            continue
        for row in read_tsv_dicts(path):
            if not summary_filter_group_row_passes(row):
                continue
            if not summary_filter_group_row_matches_next_stage(row, next_stage):
                continue
            if row.get("compare_variant", "").strip():
                return True
    return False


def variant_delta_base_label(args: argparse.Namespace) -> str:
    return safe_label(args.variant_delta_base) if args.variant_delta_base else ""


def variant_delta_new_label(args: argparse.Namespace) -> str:
    return safe_label(args.variant_delta_new) if args.variant_delta_new else ""


def partial_completion_plan_summary_recommendation_groups_path(
    args: argparse.Namespace,
) -> Path | None:
    return (
        args.partial_completion_plan_summary_recommendation_in
        or args.partial_completion_plan_summary_recommendation_out
    )


def post_prefix_graft_variant_plan_recommendation_path(
    args: argparse.Namespace,
) -> Path | None:
    if args.post_prefix_graft_variant_plan_recommendation_in:
        return args.post_prefix_graft_variant_plan_recommendation_in
    if args.post_prefix_graft_variant_plan_filter_to_partial_completion_plan_recommendations:
        return partial_completion_plan_summary_recommendation_groups_path(args)
    return None


def partial_completion_summary_filter_next_stages(args: argparse.Namespace) -> set[str]:
    explicit_stages = set(args.partial_completion_plan_summary_next_recommendation_stage)
    if explicit_stages:
        return explicit_stages
    family_stages = {
        partial_completion_family_next_stage(family)
        for family in args.partial_completion_plan_summary_family
    }
    family_stages.discard("")
    bucket_stages = {
        partial_completion_family_next_stage(partial_completion_bucket_family(bucket))
        for bucket in args.partial_completion_plan_summary_bucket
    }
    bucket_stages.discard("")
    if family_stages and bucket_stages:
        return family_stages.intersection(bucket_stages)
    return family_stages or bucket_stages


def partial_completion_recommendation_input_next_stages(
    args: argparse.Namespace,
) -> set[str]:
    path = args.partial_completion_plan_summary_recommendation_in
    if not path:
        return set()
    stages = {
        row.get(field, "").strip()
        for row in read_tsv_dicts(path)
        for field in ("next_recommendation_stage", "summary_filter_group_next_stage")
    }
    stages.discard("")
    return stages


def variant_delta_recommendation_filter_next_stages(args: argparse.Namespace) -> set[str]:
    stages = set()
    if variant_delta_filter_to_read_terminal_candidate_recommendations(args):
        stages.add("read_terminal_candidate_recommendations")
    if args.variant_delta_filter_to_read_terminal_mate_union_recommendations:
        stages.add("read_terminal_mate_union_recommendations")
    if args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations:
        stages.add("boundary_join_candidate_sweeps")
    if (
        variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(
            args
        )
        or variant_delta_filter_to_read_terminal_guard_effects_recommendations(args)
    ):
        stages.add("read_terminal_candidate_recommendations")
    if variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
        args
    ):
        stages.add("read_terminal_support_rejected_replay_recommendations")
    return stages


def variant_delta_filter_to_read_terminal_candidate_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.variant_delta_filter_to_read_terminal_candidate_recommendations
        or args.variant_delta_filter_to_read_terminal_extend_calibration_recommendations
    )


def variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations
        or args.variant_delta_filter_to_read_terminal_extend_calibration_recommendations
    )


def variant_delta_filter_to_read_terminal_guard_effects_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.variant_delta_filter_to_read_terminal_guard_effects_recommendations
        or args.variant_delta_filter_to_read_terminal_extend_calibration_recommendations
    )


def variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
    args: argparse.Namespace,
) -> bool:
    return bool(
        args.variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations
    )


def variant_delta_required_aggregate_eval_sum_deltas(args: argparse.Namespace) -> list[str]:
    values = list(args.variant_delta_require_aggregate_eval_sum_delta)
    values.extend(
        compare_variant_plan_required_column_values(
            args.compare_variant_plan,
            variant_delta_new_label(args),
            "required_eval_sum_delta",
        )
    )
    return unique_nonempty(values)


def variant_delta_required_aggregate_summary_sum_deltas(args: argparse.Namespace) -> list[str]:
    values = list(args.variant_delta_require_aggregate_summary_sum_delta)
    values.extend(
        compare_variant_plan_required_column_values(
            args.compare_variant_plan,
            variant_delta_new_label(args),
            "candidate_delta_gate",
        )
    )
    values.extend(
        compare_variant_plan_required_column_values(
            args.compare_variant_plan,
            variant_delta_new_label(args),
            "required_summary_sum_delta",
        )
    )
    return unique_nonempty(values)


def compare_variant_plan_required_column_values(
    plan_paths: list[Path],
    variant_label: str,
    column: str,
) -> list[str]:
    if not plan_paths or not variant_label:
        return []
    target = safe_label(variant_label)
    values: list[str] = []
    for path in plan_paths:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = set(reader.fieldnames or [])
            if column not in fieldnames:
                continue
            if "compare_variant" not in fieldnames:
                raise SystemExit(f"{path} is missing required column: compare_variant")
            for row in reader:
                if safe_label(row.get("compare_variant", "")) != target:
                    continue
                values.extend(split_required_values(row.get(column, "")))
    return unique_nonempty(values)


def compare_variant_plan_variant_required_report_sums(plan_paths: list[Path]) -> list[str]:
    values: list[str] = []
    for path in plan_paths:
        with path.open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fieldnames = set(reader.fieldnames or [])
            if "required_report_sum" not in fieldnames:
                continue
            if "compare_variant" not in fieldnames:
                raise SystemExit(f"{path} is missing required column: compare_variant")
            for row in reader:
                requirements = split_required_values(row.get("required_report_sum", ""))
                if not requirements:
                    continue
                variant = safe_label(row.get("compare_variant", ""))
                for requirement in requirements:
                    values.append(f"{variant}:{requirement}")
    return unique_nonempty(values)


def split_required_values(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def unique_nonempty(values: list[str]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for value in values:
        value = value.strip()
        if not value or value in seen:
            continue
        seen.add(value)
        out.append(value)
    return out


def load_compare_variant_specs(
    inline_values: list[list[str]],
    plan_paths: list[Path],
) -> list[list[str]]:
    values = [list(value) for value in inline_values]
    for path in plan_paths:
        plan_values = compare_variant_specs_from_plan(path)
        if not plan_values:
            raise SystemExit(f"{path}: no replay-ready compare variants")
        values.extend(plan_values)
    return values


def infer_variant_delta_new_from_compare_variants(args: argparse.Namespace) -> None:
    if not args.variant_delta_out or args.variant_delta_new:
        return
    labels = variant_delta_candidate_labels(args)
    if len(labels) == 1:
        args.variant_delta_new = labels[0]
        return
    group_labels = variant_delta_summary_filter_group_candidate_labels(
        args,
        set(labels),
    )
    if len(group_labels) == 1:
        args.variant_delta_new = group_labels[0]


def variant_delta_candidate_labels(args: argparse.Namespace) -> list[str]:
    labels: list[str] = []
    seen: set[str] = set()
    base_label = safe_label(args.variant_delta_base) if args.variant_delta_base else ""
    for label, _extra in load_compare_variant_specs(
        args.compare_variant,
        args.compare_variant_plan,
    ):
        safe = safe_label(label)
        if safe == base_label:
            continue
        if safe in seen:
            continue
        seen.add(safe)
        labels.append(safe)
    return labels


def variant_delta_summary_filter_group_candidate_labels(
    args: argparse.Namespace,
    allowed_labels: set[str],
) -> list[str]:
    if not allowed_labels:
        return []
    explicit_label = args.variant_delta_summary_filter_group_compare_variant
    if explicit_label:
        label = safe_label(explicit_label)
        return [label] if label in allowed_labels else []
    labels: list[str] = []
    seen: set[str] = set()
    next_stage = variant_delta_summary_filter_group_next_stage_for_inference(args)
    for path in variant_delta_summary_filter_group_paths(args):
        if not path.exists():
            continue
        for row in read_tsv_dicts(path):
            if not summary_filter_group_row_passes(row):
                continue
            if not summary_filter_group_row_matches_next_stage(row, next_stage):
                continue
            label_raw = row.get("compare_variant", "").strip()
            if not label_raw:
                continue
            label = safe_label(label_raw)
            if label not in allowed_labels or label in seen:
                continue
            seen.add(label)
            labels.append(label)
    return labels


def variant_delta_summary_filter_group_next_stage_for_inference(
    args: argparse.Namespace,
) -> str:
    if args.variant_delta_summary_filter_group_next_stage:
        return args.variant_delta_summary_filter_group_next_stage
    if args.variant_delta_filter_to_partial_completion_plan_recommendations:
        partial_stages = partial_completion_summary_filter_next_stages(args)
        if len(partial_stages) == 1:
            return next(iter(partial_stages))
        if partial_stages:
            return ""
    downstream_stages = variant_delta_recommendation_filter_next_stages(args)
    if len(downstream_stages) == 1:
        return next(iter(downstream_stages))
    return ""


def variant_delta_summary_filter_group_paths(args: argparse.Namespace) -> list[Path]:
    paths = list(args.variant_delta_summary_filter_groups)
    if args.variant_delta_filter_to_partial_completion_plan_recommendations:
        path = partial_completion_plan_summary_recommendation_groups_path(args)
        if path is not None:
            paths.append(path)
    if variant_delta_filter_to_read_terminal_candidate_recommendations(args):
        path = args.read_terminal_candidate_recommendations_recommendation_out
        if path is not None:
            paths.append(path)
    if args.variant_delta_filter_to_boundary_join_candidate_sweep_recommendations:
        path = args.boundary_join_candidate_sweeps_recommendation_out
        if path is not None:
            paths.append(path)
    if args.variant_delta_filter_to_read_terminal_mate_union_recommendations:
        path = args.read_terminal_mate_union_recommendations_recommendation_out
        if path is not None:
            paths.append(path)
    if variant_delta_filter_to_read_terminal_applied_replacement_signal_recommendations(
        args
    ):
        path = args.read_terminal_applied_replacement_signals_recommendation_out
        if path is not None:
            paths.append(path)
    if variant_delta_filter_to_read_terminal_guard_effects_recommendations(args):
        path = args.read_terminal_guard_effects_recommendation_out
        if path is not None:
            paths.append(path)
    if variant_delta_filter_to_read_terminal_support_rejected_replay_recommendations(
        args
    ):
        path = args.read_terminal_support_rejected_replay_recommendations_recommendation_out
        if path is not None:
            paths.append(path)
    return unique_paths(paths)


def unique_paths(paths: list[Path]) -> list[Path]:
    out: list[Path] = []
    seen: set[Path] = set()
    for path in paths:
        if path in seen:
            continue
        seen.add(path)
        out.append(path)
    return out


def summary_filter_group_row_passes(row: dict[str, str]) -> bool:
    recommended = row.get("recommended", "").strip().lower()
    if recommended:
        return recommended == "true"
    status = row.get("status", "").strip().lower()
    if status:
        return status in {"ok", "passed", "pass"}
    recommendation_status = row.get("recommendation_status", "").strip().lower()
    if recommendation_status:
        return recommendation_status in {"recommended", "candidate", "ok", "passed"}
    return True


def summary_filter_group_row_matches_next_stage(
    row: dict[str, str],
    next_stage: str,
) -> bool:
    if not next_stage:
        return True
    row_stages = {
        row.get(field, "").strip()
        for field in ("next_recommendation_stage", "summary_filter_group_next_stage")
    }
    row_stages.discard("")
    return not row_stages or next_stage in row_stages


def compare_variant_specs_from_plan(path: Path) -> list[list[str]]:
    values: list[list[str]] = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"compare_variant", "compare_arg"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                f"{path} is missing required column(s): {', '.join(sorted(missing))}"
            )
        for line_no, row in enumerate(reader, 2):
            label = row.get("compare_variant", "").strip()
            extra = row.get("compare_arg", "").strip()
            if not label and not extra:
                continue
            if not label or not extra:
                raise SystemExit(
                    f"{path}:{line_no}: compare_variant and compare_arg must both be set"
                )
            values.append([label, extra])
    return values


def parse_compare_variants(values: list[list[str]]) -> list[CompareVariant]:
    if not values:
        return [CompareVariant("default")]
    variants: list[CompareVariant] = []
    seen: set[str] = set()
    for label, extra in values:
        safe = safe_label(label)
        if safe in seen:
            raise SystemExit(f"duplicate --compare-variant label: {safe}")
        seen.add(safe)
        variants.append(CompareVariant(safe, tuple(shlex.split(extra))))
    return variants


def compare_dir_for(base: Path, variant: CompareVariant, use_labeled_dirs: bool) -> Path:
    if not use_labeled_dirs:
        return base
    return base / variant.label


def aggregate_panel_summary(outdir: Path, manifest_rows: list[dict[str, str]]) -> None:
    rows: list[dict[str, str]] = []
    for manifest in manifest_rows:
        summary_path = Path(manifest["compare_dir"]) / "summary.tsv"
        if not summary_path.exists():
            continue
        for row in read_tsv_dicts(summary_path):
            rows.append({**manifest, **row})
    write_tsv(outdir / "panel_summary.tsv", rows)


def read_tsv_dicts(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    seen = set()
    for row in rows:
        for key in row:
            if key not in seen:
                fieldnames.append(key)
                seen.add(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def parse_csv_list(text: str) -> list[str]:
    values: list[str] = []
    for field in text.split(","):
        stripped = field.strip()
        if stripped:
            values.append(stripped)
    return values


def safe_label(text: str) -> str:
    label = "".join(ch if ch.isalnum() or ch in "._-" else "-" for ch in text.strip())
    label = label.strip(".-_")
    if not label:
        raise SystemExit(f"invalid empty label derived from {text!r}")
    return label


def is_finite(value: float) -> bool:
    return value == value and value not in {float("inf"), float("-inf")}


if __name__ == "__main__":
    raise SystemExit(main())
