#!/usr/bin/env python3
"""Build the bounded MCP report artifact for decision-fidelity results."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import math
import sqlite3
from pathlib import Path
from typing import Iterable


TOOL_ORDER = {
    "oracle": 0,
    "mintx": 1,
    "mintx_unitigs": 2,
    "mintx_precise": 3,
    "rnaspades": 4,
    "trinity": 5,
    "rnabloom": 6,
    "translig": 7,
}
SCENARIO_ORDER = {
    "clean": 0,
    "degraded": 1,
    "low_depth": 2,
    "high_error": 3,
    "ambiguity": 4,
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-dir", type=Path, required=True)
    parser.add_argument("--sensitivity-summary-dir", type=Path, required=True)
    parser.add_argument("--public-runs", type=Path, required=True)
    parser.add_argument("--public-summary", type=Path, required=True)
    parser.add_argument("--qa", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    tool_summary_raw = read_tsv(args.summary_dir / "tool_summary.tsv")
    sensitivity_tool_summary_raw = read_tsv(
        args.sensitivity_summary_dir / "tool_summary.tsv"
    )
    scenario_raw = read_tsv(args.summary_dir / "scenario_summary.tsv")
    all_runs_raw = read_tsv(args.summary_dir / "all_runs.tsv")
    paired_raw = read_tsv(args.summary_dir / "paired_vs_mintx.tsv")
    validation_raw = read_tsv(args.summary_dir / "validation_checks.tsv")
    public_runs_raw = read_tsv(args.public_runs)
    public_summary_raw = read_tsv(args.public_summary)
    qa_raw = read_tsv(args.qa)

    tool_summary = [numeric_tool_row(row) for row in tool_summary_raw]
    tool_summary.sort(key=lambda row: TOOL_ORDER.get(str(row["tool"]), 99))
    scenario = [numeric_scenario_row(row) for row in scenario_raw]
    scenario.sort(
        key=lambda row: (
            SCENARIO_ORDER.get(str(row["scenario"]), 99),
            TOOL_ORDER.get(str(row["tool"]), 99),
        )
    )
    case_tradeoff = [
        {
            "case_id": row["case_id"],
            "seed": int(row["seed"]),
            "scenario": row["scenario"],
            "tool": row["tool"],
            "gene_de_mcc": number(row["gene_de_mcc"]),
            "isoform_switch_auprc": number(row["isoform_switch_auprc"]),
            "gene_de_false_positive_rate": number(row["gene_de_false_positive_rate"]),
            "end_to_end_seconds": number(row["end_to_end_seconds"]),
            "end_to_end_seconds_log10": math.log10(
                max(number(row["end_to_end_seconds"]), 1e-9)
            ),
            "end_to_end_peak_rss_mib": number(row["end_to_end_peak_rss_bytes"])
            / (1024 * 1024),
            "salmon_percent_mapped_mean": number(row["salmon_percent_mapped_mean"]),
            "assembly_full_transcript_recall": number(
                row["assembly_eval_full_transcript_recall"]
            ),
            "assigned_truth_transcripts": number(row["assigned_truth_transcripts"]),
            "mean_assigned_records_per_truth_transcript": number(
                row["mean_assigned_records_per_truth_transcript"]
            ),
        }
        for row in all_runs_raw
        if row["tool"] != "oracle" and row.get("status") == "ok"
    ]
    paired = [
        {
            "comparison_tool": row["comparison_tool"],
            "metric": row["metric"],
            "direction": row["direction"],
            "paired_cases": int(row["paired_cases"]),
            "paired_seeds": int(row["paired_seeds"]),
            "mean_delta": number(row["mean_delta_comparison_minus_mintx"]),
            "ci95_lower": number(row["bootstrap_ci95_lower"]),
            "ci95_upper": number(row["bootstrap_ci95_upper"]),
            "comparison_mean": number(row["comparison_mean"]),
            "mintx_mean": number(row["baseline_mean"]),
            "better_cases": int(row["comparison_better_cases"]),
        }
        for row in paired_raw
        if row["metric"] in {"gene_de_mcc", "isoform_switch_auprc"}
    ]
    public_summary = [numeric_public_row(row) for row in public_summary_raw]
    public_summary.sort(key=lambda row: TOOL_ORDER.get(str(row["tool"]), 99))
    public_runs = [numeric_public_run(row) for row in public_runs_raw]
    tool_versions = []
    for tool in sorted(
        {row["tool"] for row in all_runs_raw},
        key=lambda value: TOOL_ORDER.get(value, 99),
    ):
        version = next(
            (
                row.get("tool_version", "")
                for row in all_runs_raw
                if row["tool"] == tool and row.get("tool_version")
            ),
            "",
        )
        tool_versions.append({"tool": tool, "version": version})
    qa = [
        {
            "check": row["check"],
            "status": row["status"],
            "observed": row["observed"],
            "expected": row["expected"],
            "note": row.get("note", ""),
        }
        for row in qa_raw
    ]
    validation = {row["check"]: row for row in validation_raw}

    by_tool = {str(row["tool"]): row for row in tool_summary}
    mintx = by_tool["mintx"]
    unitigs = by_tool["mintx_unitigs"]
    precise = by_tool["mintx_precise"]
    nonoracle = [row for row in tool_summary if row["tool"] != "oracle"]
    best_mcc = max(nonoracle, key=lambda row: row["gene_de_mcc_mean"])
    best_switch = max(nonoracle, key=lambda row: row["isoform_switch_auprc_mean"])
    fastest = min(nonoracle, key=lambda row: row["end_to_end_seconds_mean"])
    overall = validation["mintx_overall_acceptance"]
    speed_gate = validation["mintx_end_to_end_speedup"]
    acceptance_label = "PASS" if overall["status"] == "pass" else "FAIL"
    public_mintx = next(row for row in public_summary if row["tool"] == "mintx")
    public_best = max(
        (row for row in public_summary if row["tool"] != "oracle"),
        key=lambda row: row["abundance_rank_spearman_mean"],
    )
    sensitivity_by_tool = {
        row["tool"]: numeric_tool_row(row) for row in sensitivity_tool_summary_raw
    }
    sensitivity_summary = []
    for threshold_label, summary in (
        ("product min-count=4", by_tool),
        ("explicit min-count=2", sensitivity_by_tool),
    ):
        for tool in ("mintx", "mintx_precise"):
            row = summary[tool]
            sensitivity_summary.append(
                {
                    "profile": threshold_label,
                    "tool": tool,
                    "gene_de_mcc_mean": row["gene_de_mcc_mean"],
                    "isoform_switch_auprc_mean": row["isoform_switch_auprc_mean"],
                    "gene_de_false_positive_rate_mean": row[
                        "gene_de_false_positive_rate_mean"
                    ],
                    "end_to_end_seconds_mean": row["end_to_end_seconds_mean"],
                    "assembly_eval_kmer_recall_mean": row[
                        "assembly_eval_kmer_recall_mean"
                    ],
                    "salmon_percent_mapped_mean_mean": row[
                        "salmon_percent_mapped_mean_mean"
                    ],
                }
            )
    mintx_assembly_seconds = mean_tool_field(
        all_runs_raw, "mintx", "assembly_seconds"
    )
    unitigs_assembly_seconds = mean_tool_field(
        all_runs_raw, "mintx_unitigs", "assembly_seconds"
    )
    precise_assembly_seconds = mean_tool_field(
        all_runs_raw, "mintx_precise", "assembly_seconds"
    )
    continuous_full_phase_seconds = mean_tool_field(
        all_runs_raw, "mintx", "assembly_phase_continuous_full_ms"
    ) / 1000.0
    continuous_full_phase_share = (
        continuous_full_phase_seconds / mintx_assembly_seconds
    )
    translig = by_tool["translig"]
    fixed_downstream_seconds = mintx["end_to_end_seconds_mean"] - mintx_assembly_seconds
    target_end_to_end_seconds = translig["end_to_end_seconds_mean"] / 2.0
    target_assembly_seconds = max(
        0.0, target_end_to_end_seconds - fixed_downstream_seconds
    )
    headline = [
        {
            "acceptance": acceptance_label,
            "mintx_gene_mcc": mintx["gene_de_mcc_mean"],
            "best_gene_mcc": best_mcc["gene_de_mcc_mean"],
            "best_gene_mcc_tool": best_mcc["tool"],
            "mintx_switch_auprc": mintx["isoform_switch_auprc_mean"],
            "best_switch_auprc": best_switch["isoform_switch_auprc_mean"],
            "best_switch_tool": best_switch["tool"],
            "mintx_seconds": mintx["end_to_end_seconds_mean"],
            "fastest_seconds": fastest["end_to_end_seconds_mean"],
            "fastest_tool": fastest["tool"],
            "quality_frontier_speedup": maybe_number(speed_gate["observed"]),
            "public_mintx_spearman": public_mintx["abundance_rank_spearman_mean"],
            "public_best_spearman": public_best["abundance_rank_spearman_mean"],
            "public_best_tool": public_best["tool"],
            "unitigs_gene_mcc": unitigs["gene_de_mcc_mean"],
            "unitigs_switch_auprc": unitigs["isoform_switch_auprc_mean"],
            "unitigs_seconds": unitigs["end_to_end_seconds_mean"],
            "precise_gene_mcc": precise["gene_de_mcc_mean"],
            "precise_switch_auprc": precise["isoform_switch_auprc_mean"],
            "precise_seconds": precise["end_to_end_seconds_mean"],
            "mintx_mapping_percent": mintx["salmon_percent_mapped_mean_mean"],
            "mintx_assembly_seconds": mintx_assembly_seconds,
            "unitigs_assembly_seconds": unitigs_assembly_seconds,
            "precise_assembly_seconds": precise_assembly_seconds,
            "continuous_full_phase_seconds": continuous_full_phase_seconds,
            "continuous_full_phase_share": continuous_full_phase_share,
            "target_end_to_end_seconds": target_end_to_end_seconds,
            "target_assembly_seconds": target_assembly_seconds,
        }
    ]
    raw_datasets = {
        "headline": headline,
        "tool_summary": tool_summary,
        "scenario_summary": scenario,
        "case_tradeoff": case_tradeoff,
        "paired_quality": paired,
        "sensitivity_summary": sensitivity_summary,
        "public_summary": public_summary,
        "public_runs": public_runs,
        "tool_versions": tool_versions,
        "qa_checks": qa,
    }
    sqlite_path = args.out.parent / "report_sources.sqlite"
    write_sqlite_snapshot(sqlite_path, raw_datasets)
    datasets = read_sqlite_snapshot(sqlite_path, raw_datasets)
    generated_at = dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    sources = build_sources(args, generated_at, sqlite_path)
    title = "MinTx製品既定の再ベースライン：品質は接近、速度は逆転"
    technical = technical_summary(
        acceptance_label,
        mintx,
        unitigs,
        precise,
        best_mcc,
        best_switch,
        speed_gate,
        continuous_full_phase_share,
    )
    manifest = {
        "version": 1,
        "surface": "report",
        "title": title,
        "description": "製品既定continuous-fullをmatched unitigs、precise、外部assemblerと下流判断・速度の両面で比較する技術レポート。",
        "generatedAt": generated_at,
        "sources": sources,
        "cards": build_cards(),
        "charts": build_charts(),
        "tables": build_tables(),
        "blocks": build_blocks(
            title,
            technical,
            acceptance_label,
            mintx,
            unitigs,
            precise,
            translig,
            continuous_full_phase_share,
            target_assembly_seconds,
        ),
    }
    snapshot = {
        "version": 1,
        "generatedAt": generated_at,
        "status": "ready",
        "datasets": datasets,
    }
    artifact = {
        "surface": "report",
        "manifest": manifest,
        "snapshot": snapshot,
        "sources": sources,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(artifact, ensure_ascii=False, indent=2) + "\n")
    print(args.out)
    return 0


def build_sources(
    args: argparse.Namespace, generated_at: str, sqlite_path: Path
) -> list[dict[str, object]]:
    common_metrics = [
        "Gene-DE MCC = Matthews correlation from truth-vs-called DE genes at padj≤0.10 and |log2FC|≥0.50.",
        "Isoform-switch AUPRC ranks genes by maximum isoform-proportion shift × evidence z; truth positives are programmed switches.",
        "End-to-end seconds = assembly + Salmon index + six Salmon quantifications + DESeq2 wall time.",
    ]
    dataset_descriptions = {
        "headline": "Headline decision gates and synthetic/public comparisons used by the metric cards.",
        "tool_summary": "25-case aggregate by tool for the synthetic decision-fidelity panel.",
        "scenario_summary": "Synthetic decision metrics aggregated by scenario and tool.",
        "case_tradeoff": "Case-level synthetic quality, assembly-driver, and resource observations.",
        "paired_quality": "Seed-cluster paired bootstrap contrasts against MinTx.",
        "sensitivity_summary": "Product min-count=4 versus explicit min-count=2 sensitivity comparison for continuous-full and precise.",
        "public_summary": "Three-public-run abundance-bootstrap aggregate by tool.",
        "public_runs": "Three public RNA-seq runs × five deterministic paired bootstraps × seven tools.",
        "tool_versions": "Tool versions captured from successful benchmark rows.",
        "qa_checks": "Independent completeness, range, arithmetic, resource, oracle, and empty-assembly checks.",
    }
    public_metrics = [
        "Abundance-rank Spearman = rank correlation of assembled-and-truth-assigned TPM versus reference-transcript TPM among reference-supported transcripts.",
        "Top-decile overlap = intersection share between assembler and reference top-10% abundance sets.",
        "A successful tool run that emits zero transcripts is retained and scored as zero rank concordance, coverage, and mapping rather than excluded.",
    ]
    sources: list[dict[str, object]] = []
    for dataset, description in dataset_descriptions.items():
        is_public = dataset.startswith("public")
        is_qa = dataset == "qa_checks"
        sources.append(
            {
                "id": f"{dataset}_source",
                "label": description,
                "path": str(sqlite_path),
                "query": {
                    "language": "sql",
                    "engine": "sqlite",
                    "sql": f'SELECT * FROM "{dataset}"',
                    "executed_at": generated_at,
                    "description": description,
                    "tables_used": [dataset],
                    "filters": (
                        ["status=ok", "same paired bootstrap draws for every tool"]
                        if is_public
                        else ["all independent QA rows"]
                        if is_qa
                        else ["status=ok", "2 threads/tool"]
                    ),
                    "metric_definitions": (
                        public_metrics
                        if is_public
                        else ["Every QA row must have status=pass."]
                        if is_qa
                        else common_metrics
                    ),
                },
            }
        )
    sources.append(
        {
            "id": "methods",
            "label": "Benchmark implementation",
            "path": "bench/generate_decision_fidelity_panel.py",
            "query": {
                "language": "python+r",
                "description": "Generator, runner, evaluator, summarizer, public bootstrap validator, and report builder in bench/.",
                "tables_used": [
                    "bench/generate_decision_fidelity_panel.py",
                    "bench/run_decision_fidelity_panel.py",
                    "bench/evaluate_decision_fidelity.py",
                    "bench/summarize_decision_fidelity.py",
                    "bench/run_public_abundance_stability.py",
                ],
            },
        }
    )
    return sources


def write_sqlite_snapshot(
    path: Path, datasets: dict[str, list[dict[str, object]]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(path) as connection:
        for table, rows in datasets.items():
            columns: list[str] = []
            for row in rows:
                for column in row:
                    if column not in columns:
                        columns.append(column)
            if not columns:
                raise ValueError(f"dataset has no columns: {table}")
            quoted_table = quote_identifier(table)
            connection.execute(f"DROP TABLE IF EXISTS {quoted_table}")
            definitions = ", ".join(
                f"{quote_identifier(column)} {sqlite_type(row.get(column) for row in rows)}"
                for column in columns
            )
            connection.execute(f"CREATE TABLE {quoted_table} ({definitions})")
            placeholders = ", ".join("?" for _ in columns)
            connection.executemany(
                f"INSERT INTO {quoted_table} VALUES ({placeholders})",
                [tuple(row.get(column) for column in columns) for row in rows],
            )


def read_sqlite_snapshot(
    path: Path, datasets: dict[str, list[dict[str, object]]]
) -> dict[str, list[dict[str, object]]]:
    result: dict[str, list[dict[str, object]]] = {}
    with sqlite3.connect(path) as connection:
        for table in datasets:
            cursor = connection.execute(f"SELECT * FROM {quote_identifier(table)}")
            columns = [item[0] for item in cursor.description]
            result[table] = [dict(zip(columns, row, strict=True)) for row in cursor]
    return result


def sqlite_type(values: Iterable[object]) -> str:
    materialized = [value for value in values if value is not None]
    if materialized and all(isinstance(value, (bool, int)) for value in materialized):
        return "INTEGER"
    if materialized and all(
        isinstance(value, (bool, int, float)) for value in materialized
    ):
        return "REAL"
    return "TEXT"


def quote_identifier(value: str) -> str:
    return '"' + value.replace('"', '""') + '"'


def build_cards() -> list[dict[str, object]]:
    return [
        {
            "id": "acceptance",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "事前定義した科学的非劣性・FPR・2×速度の全ゲート。",
            "metrics": [{"label": "MinTx 事前基準", "field": "acceptance"}],
        },
        {
            "id": "gene_mcc",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "25ケース平均。1に近いほどGene-DE判断を正しく再現。",
            "metrics": [
                {
                    "label": "MinTx Gene-DE MCC",
                    "field": "mintx_gene_mcc",
                    "format": "number",
                },
                {"label": "Best", "field": "best_gene_mcc", "format": "number"},
            ],
        },
        {
            "id": "switch_auprc",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "25ケース平均。1に近いほどisoform-switchの順位付けが良好。",
            "metrics": [
                {
                    "label": "MinTx Switch AUPRC",
                    "field": "mintx_switch_auprc",
                    "format": "number",
                },
                {"label": "Best", "field": "best_switch_auprc", "format": "number"},
            ],
        },
        {
            "id": "speedup",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "科学的品質フロンティア上で最速の比較ツールに対するend-to-end速度比。",
            "metrics": [
                {
                    "label": "Quality-frontier speedup",
                    "field": "quality_frontier_speedup",
                    "format": "number",
                },
                {
                    "label": "MinTx seconds",
                    "field": "mintx_seconds",
                    "format": "number",
                },
            ],
        },
        {
            "id": "public_rank",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "3公開ラン×5 paired bootstrapでの参照定量順位との平均Spearman。",
            "metrics": [
                {
                    "label": "MinTx public Spearman",
                    "field": "public_mintx_spearman",
                    "format": "number",
                },
                {"label": "Best", "field": "public_best_spearman", "format": "number"},
            ],
        },
        {
            "id": "full_chase_cost",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "MinTx assembly時間のうちcontinuous-full候補生成・選択phaseが占める割合。",
            "metrics": [
                {
                    "label": "Continuous-full phase share",
                    "field": "continuous_full_phase_share",
                    "format": "percent",
                },
                {
                    "label": "Phase seconds",
                    "field": "continuous_full_phase_seconds",
                    "format": "number",
                },
            ],
        },
        {
            "id": "mapping",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "6 synthetic samplesのSalmon mapping率をケース平均した値。",
            "metrics": [
                {
                    "label": "MinTx mapped",
                    "field": "mintx_mapping_percent",
                    "format": "number",
                    "unit": "%",
                }
            ],
        },
    ]


def build_charts() -> list[dict[str, object]]:
    common_tooltip = [
        {"field": "cases", "label": "Cases", "type": "quantitative"},
        {
            "field": "gene_de_false_positive_rate_mean",
            "label": "Gene-DE FPR",
            "type": "quantitative",
        },
        {
            "field": "end_to_end_seconds_mean",
            "label": "End-to-end seconds",
            "type": "quantitative",
        },
    ]
    return [
        {
            "id": "scenario_gene_mcc",
            "title": "Scenario別 Gene-DE MCC",
            "subtitle": "oracleは実験設計・定量側の上限、その他はアセンブリを含むend-to-end結果。",
            "intent": "comparison",
            "type": "bar",
            "dataset": "scenario_summary",
            "sourceId": "scenario_summary_source",
            "encodings": {
                "x": {"field": "scenario", "type": "nominal", "label": "Scenario"},
                "y": {
                    "field": "gene_de_mcc_mean",
                    "type": "quantitative",
                    "label": "Mean MCC",
                },
                "color": {"field": "tool", "type": "nominal", "label": "Tool"},
                "tooltip": common_tooltip,
            },
            "settings": {"groupMode": "grouped", "showValues": False},
            "legend": {"position": "bottom", "sort": "spec"},
            "palette": {"kind": "categorical"},
            "layout": "full",
        },
        {
            "id": "scenario_switch",
            "title": "Scenario別 Isoform-switch AUPRC",
            "subtitle": "同じtruth・quantifier・呼び出し閾値で、assembly由来の順位劣化を比較。",
            "intent": "comparison",
            "type": "bar",
            "dataset": "scenario_summary",
            "sourceId": "scenario_summary_source",
            "encodings": {
                "x": {"field": "scenario", "type": "nominal", "label": "Scenario"},
                "y": {
                    "field": "isoform_switch_auprc_mean",
                    "type": "quantitative",
                    "label": "Mean AUPRC",
                },
                "color": {"field": "tool", "type": "nominal", "label": "Tool"},
                "tooltip": common_tooltip,
            },
            "settings": {"groupMode": "grouped", "showValues": False},
            "legend": {"position": "bottom", "sort": "spec"},
            "palette": {"kind": "categorical"},
            "layout": "full",
        },
        {
            "id": "recall_switch_driver",
            "title": "Full-transcript recallとSwitch判断精度",
            "subtitle": "各点は1 tool×1 seed×1 scenario。相関は機構の示唆であり、tool差を調整した因果推定ではない。",
            "intent": "relationship",
            "type": "scatter",
            "dataset": "case_tradeoff",
            "sourceId": "case_tradeoff_source",
            "encodings": {
                "x": {
                    "field": "assembly_full_transcript_recall",
                    "type": "quantitative",
                    "label": "Full transcript recall",
                },
                "y": {
                    "field": "isoform_switch_auprc",
                    "type": "quantitative",
                    "label": "Switch AUPRC",
                },
                "color": {"field": "tool", "type": "nominal", "label": "Tool"},
                "tooltip": [
                    {"field": "case_id", "label": "Case", "type": "text"},
                    {"field": "scenario", "label": "Scenario", "type": "text"},
                    {
                        "field": "assigned_truth_transcripts",
                        "label": "Assigned truth tx",
                        "type": "quantitative",
                    },
                    {
                        "field": "mean_assigned_records_per_truth_transcript",
                        "label": "Records/truth tx",
                        "type": "quantitative",
                    },
                    {
                        "field": "gene_de_mcc",
                        "label": "Gene-DE MCC",
                        "type": "quantitative",
                    },
                ],
            },
            "legend": {"position": "bottom", "sort": "spec"},
            "palette": {"kind": "categorical"},
            "layout": "full",
        },
        {
            "id": "case_tradeoff",
            "title": "ケース単位のEnd-to-end時間とSwitch判断精度",
            "subtitle": "x軸はlog10秒。各点は1 tool×1 seed×1 scenarioで、平均値の裏にあるばらつきを表示。",
            "intent": "relationship",
            "type": "scatter",
            "dataset": "case_tradeoff",
            "sourceId": "case_tradeoff_source",
            "encodings": {
                "x": {
                    "field": "end_to_end_seconds_log10",
                    "type": "quantitative",
                    "label": "log10 end-to-end seconds",
                },
                "y": {
                    "field": "isoform_switch_auprc",
                    "type": "quantitative",
                    "label": "Switch AUPRC",
                },
                "color": {"field": "tool", "type": "nominal", "label": "Tool"},
                "tooltip": [
                    {"field": "case_id", "label": "Case", "type": "text"},
                    {"field": "scenario", "label": "Scenario", "type": "text"},
                    {
                        "field": "end_to_end_seconds",
                        "label": "Seconds",
                        "type": "quantitative",
                    },
                    {
                        "field": "gene_de_mcc",
                        "label": "Gene-DE MCC",
                        "type": "quantitative",
                    },
                    {
                        "field": "end_to_end_peak_rss_mib",
                        "label": "Peak RSS MiB",
                        "type": "quantitative",
                    },
                ],
            },
            "legend": {"position": "bottom", "sort": "spec"},
            "palette": {"kind": "categorical"},
            "layout": "full",
        },
        {
            "id": "public_rank",
            "title": "公開RNA-seqの参照定量順位との一致",
            "subtitle": "3ランのsample-level平均。bootstrap SDと最悪sampleは表で監査可能。",
            "intent": "comparison",
            "type": "bar",
            "dataset": "public_summary",
            "sourceId": "public_summary_source",
            "encodings": {
                "x": {"field": "tool", "type": "nominal", "label": "Tool"},
                "y": {
                    "field": "abundance_rank_spearman_mean",
                    "type": "quantitative",
                    "label": "Mean Spearman",
                },
                "tooltip": [
                    {
                        "field": "abundance_rank_spearman_min_sample",
                        "label": "Min sample",
                        "type": "quantitative",
                    },
                    {
                        "field": "abundance_rank_spearman_bootstrap_sd",
                        "label": "Bootstrap SD",
                        "type": "quantitative",
                    },
                    {
                        "field": "abundance_rank_spearman_between_sample_sd",
                        "label": "Between-sample SD",
                        "type": "quantitative",
                    },
                    {
                        "field": "top_decile_overlap_mean",
                        "label": "Top-decile overlap",
                        "type": "quantitative",
                    },
                    {
                        "field": "reference_tpm_covered_fraction_mean",
                        "label": "Reference TPM covered",
                        "type": "quantitative",
                    },
                ],
            },
            "settings": {"showValues": True, "sort": "descending"},
            "labels": {"values": "auto"},
            "layout": "full",
        },
    ]


def build_tables() -> list[dict[str, object]]:
    return [
        {
            "id": "tool_scorecard",
            "title": "Synthetic tool scorecard",
            "subtitle": "25ケース平均。RSSはプロセス計測、時間は2-thread end-to-end wall time。",
            "dataset": "tool_summary",
            "sourceId": "tool_summary_source",
            "defaultSort": {"field": "isoform_switch_auprc_mean", "direction": "desc"},
            "density": "dense",
            "columns": [
                {"field": "tool", "label": "Tool", "type": "text"},
                {"field": "completed_cases", "label": "Cases", "type": "number"},
                {"field": "gene_de_mcc_mean", "label": "Gene MCC", "type": "number"},
                {
                    "field": "isoform_switch_auprc_mean",
                    "label": "Switch AUPRC",
                    "type": "number",
                },
                {
                    "field": "assembly_eval_full_transcript_recall_mean",
                    "label": "Full tx recall",
                    "type": "number",
                },
                {
                    "field": "truth_assigned_quantified_read_fraction_mean",
                    "label": "Assigned reads",
                    "format": "percent",
                },
                {
                    "field": "gene_de_false_positive_rate_mean",
                    "label": "Gene FPR",
                    "type": "number",
                },
                {
                    "field": "log2_fold_change_concordance_mean",
                    "label": "LFC CCC",
                    "type": "number",
                },
                {
                    "field": "end_to_end_seconds_mean",
                    "label": "Seconds",
                    "type": "number",
                },
                {
                    "field": "end_to_end_peak_rss_mib_mean",
                    "label": "Peak RSS MiB",
                    "type": "number",
                },
                {
                    "field": "scientifically_noninferior_share",
                    "label": "Noninferior share",
                    "format": "percent",
                },
                {"field": "pareto_share", "label": "Pareto share", "format": "percent"},
            ],
            "layout": "full",
        },
        {
            "id": "paired_quality",
            "title": "MinTxとの差：seed-cluster paired bootstrap",
            "subtitle": "delta = comparison − MinTx。CIはseedを再標本化し、同一seed内の5 scenarioをclusterとして保持。",
            "dataset": "paired_quality",
            "sourceId": "paired_quality_source",
            "defaultSort": {"field": "metric", "direction": "asc"},
            "density": "dense",
            "columns": [
                {"field": "comparison_tool", "label": "Comparison", "type": "text"},
                {"field": "metric", "label": "Metric", "type": "text"},
                {
                    "field": "mean_delta",
                    "label": "Mean delta",
                    "type": "number",
                    "movement": True,
                },
                {"field": "ci95_lower", "label": "CI lower", "type": "number"},
                {"field": "ci95_upper", "label": "CI upper", "type": "number"},
                {"field": "paired_cases", "label": "Cases", "type": "number"},
                {"field": "paired_seeds", "label": "Seeds", "type": "number"},
                {"field": "better_cases", "label": "Better cases", "type": "number"},
            ],
            "layout": "full",
        },
        {
            "id": "sensitivity_scorecard",
            "title": "Min-count sensitivity",
            "subtitle": "同一25ケース。製品既定4と、旧runnerが強制していた明示2を比較。",
            "dataset": "sensitivity_summary",
            "sourceId": "sensitivity_summary_source",
            "defaultSort": {"field": "profile", "direction": "desc"},
            "density": "spacious",
            "columns": [
                {"field": "profile", "label": "Threshold", "type": "text"},
                {"field": "tool", "label": "Profile", "type": "text"},
                {"field": "gene_de_mcc_mean", "label": "Gene MCC", "type": "number"},
                {
                    "field": "isoform_switch_auprc_mean",
                    "label": "Switch AUPRC",
                    "type": "number",
                },
                {
                    "field": "assembly_eval_kmer_recall_mean",
                    "label": "K-mer recall",
                    "type": "number",
                },
                {
                    "field": "salmon_percent_mapped_mean_mean",
                    "label": "Mapped %",
                    "type": "number",
                },
                {
                    "field": "end_to_end_seconds_mean",
                    "label": "Seconds",
                    "type": "number",
                },
            ],
            "layout": "full",
        },
        {
            "id": "public_scorecard",
            "title": "Public abundance-bootstrap scorecard",
            "subtitle": "各toolは3公開ラン×5 bootstrap。oracleは参照定量そのもの。",
            "dataset": "public_summary",
            "sourceId": "public_summary_source",
            "defaultSort": {
                "field": "abundance_rank_spearman_mean",
                "direction": "desc",
            },
            "density": "dense",
            "columns": [
                {"field": "tool", "label": "Tool", "type": "text"},
                {"field": "samples", "label": "Samples", "type": "number"},
                {
                    "field": "abundance_rank_spearman_mean",
                    "label": "Mean Spearman",
                    "type": "number",
                },
                {
                    "field": "abundance_rank_spearman_min_sample",
                    "label": "Min sample",
                    "type": "number",
                },
                {
                    "field": "abundance_rank_spearman_bootstrap_sd",
                    "label": "Bootstrap SD",
                    "type": "number",
                },
                {
                    "field": "abundance_rank_spearman_between_sample_sd",
                    "label": "Between-sample SD",
                    "type": "number",
                },
                {
                    "field": "top_decile_overlap_mean",
                    "label": "Top-10% overlap",
                    "type": "number",
                },
                {
                    "field": "reference_tpm_covered_fraction_mean",
                    "label": "TPM covered",
                    "format": "percent",
                },
                {
                    "field": "salmon_percent_mapped_mean",
                    "label": "Mapped %",
                    "type": "number",
                },
                {
                    "field": "empty_assembly_samples",
                    "label": "Empty samples",
                    "type": "number",
                },
            ],
            "layout": "full",
        },
        {
            "id": "tool_versions",
            "title": "Tool versions",
            "subtitle": "各実行行に保存されたversion probeの代表値。",
            "dataset": "tool_versions",
            "sourceId": "tool_versions_source",
            "defaultSort": {"field": "tool", "direction": "asc"},
            "density": "dense",
            "columns": [
                {"field": "tool", "label": "Tool", "type": "text"},
                {"field": "version", "label": "Version", "type": "text"},
            ],
            "layout": "full",
        },
        {
            "id": "qa_checks",
            "title": "Result QA",
            "subtitle": "構造・完走・範囲・混同行列算術・oracle同一性の独立再計算。",
            "dataset": "qa_checks",
            "sourceId": "qa_checks_source",
            "defaultSort": {"field": "status", "direction": "asc"},
            "density": "dense",
            "columns": [
                {"field": "check", "label": "Check", "type": "text"},
                {"field": "status", "label": "Status", "type": "text"},
                {"field": "observed", "label": "Observed", "type": "text"},
                {"field": "expected", "label": "Expected", "type": "text"},
                {"field": "note", "label": "Note", "type": "text"},
            ],
            "layout": "full",
        },
    ]


def build_blocks(
    title: str,
    technical: str,
    acceptance: str,
    mintx: dict[str, object],
    unitigs: dict[str, object],
    precise: dict[str, object],
    translig: dict[str, object],
    continuous_full_phase_share: float,
    target_assembly_seconds: float,
) -> list[dict[str, object]]:
    recommendation = (
        "現時点でMinTxを判断精度が必要な一次解析へ単独採用できる。公開データのcondition-contrast検証を追加し、preset固定後に再確認する。"
        if acceptance == "PASS"
        else (
            "単一のglobal preset調整ではなく、**preciseを高速基盤にして必要componentだけnoisy chaseを起動する**構成へ移す。"
            f"最優先の性能目標はassembly平均を{target_assembly_seconds:.2f}秒以下へ下げること。品質側はhigh-errorのread coverage回復と、"
            "degraded/high-errorのisoform分離を別trackで扱い、同じ未見seedゲートへ再投入する。"
        )
    )
    return [
        {"id": "title", "type": "markdown", "body": f"# {title}", "layout": "full"},
        {"id": "technical", "type": "markdown", "body": technical, "layout": "full"},
        {
            "id": "headline_metrics",
            "type": "metric-strip",
            "cardIds": [
                "acceptance",
                "gene_mcc",
                "switch_auprc",
                "speedup",
                "full_chase_cost",
                "mapping",
            ],
            "layout": "full",
        },
        {
            "id": "findings",
            "type": "markdown",
            "body": (
                "## 製品既定はGene-DEで外部最良群へ接近したが、switchと速度が残る\n\n"
                f"continuous-fullのGene-DE MCCは{mintx['gene_de_mcc_mean']:.3f}で、TransLiGの{translig['gene_de_mcc_mean']:.3f}との差は"
                f"{translig['gene_de_mcc_mean'] - mintx['gene_de_mcc_mean']:.3f}。一方switch AUPRCは{mintx['isoform_switch_auprc_mean']:.3f}で、"
                f"差は{translig['isoform_switch_auprc_mean'] - mintx['isoform_switch_auprc_mean']:.3f}残る。matched unitigsからはMCC "
                f"+{mintx['gene_de_mcc_mean'] - unitigs['gene_de_mcc_mean']:.3f}、switch +{mintx['isoform_switch_auprc_mean'] - unitigs['isoform_switch_auprc_mean']:.3f}改善したが、"
                f"end-to-end時間を{mintx['end_to_end_seconds_mean'] - unitigs['end_to_end_seconds_mean']:.2f}秒追加した。"
            ),
            "sourceId": "tool_summary_source",
            "layout": "full",
        },
        {
            "id": "gene_chart",
            "type": "chart",
            "chartId": "scenario_gene_mcc",
            "layout": "full",
        },
        {
            "id": "switch_findings",
            "type": "markdown",
            "body": "## Switch残差はhigh-errorとdegradedに集中する\n\ncleanでは外部最良との差が小さい一方、high-errorはread mappingとk-mer回収の不足、degradedは高いGene-DE MCCに対してswitchだけが低い。前者はgraph recovery、後者はminor-isoform分離の問題として分けて扱う必要がある。",
            "sourceId": "scenario_summary_source",
            "layout": "full",
        },
        {
            "id": "switch_chart",
            "type": "chart",
            "chartId": "scenario_switch",
            "layout": "full",
        },
        {
            "id": "sensitivity",
            "type": "markdown",
            "body": "## min-count=2は製品性能を大幅に過小評価していた\n\n旧runnerの明示2は製品既定4を上書きしていた。continuous-fullでは4へ戻すだけでMCC・switch AUPRC・k-mer recall・mappingが同時に改善したため、今後はCLI既定値とbenchmark provenanceを必須ゲートにする。",
            "sourceId": "sensitivity_summary_source",
            "layout": "full",
        },
        {
            "id": "sensitivity_table_block",
            "type": "table",
            "tableId": "sensitivity_scorecard",
            "layout": "full",
        },
        {
            "id": "driver",
            "type": "markdown",
            "body": "## Assembly Drivers of Decision Loss\n\nSwitch判断低下が単なるmapping率の問題か、isoformの完全回収・断片化の問題かを分けるため、full-transcript recall、truth transcript数、records/truth transcriptを同じケース粒度で保持した。散布図は関連を可視化するが、tool固有差を除いた因果効果とは解釈しない。",
            "sourceId": "case_tradeoff_source",
            "layout": "full",
        },
        {
            "id": "driver_chart",
            "type": "chart",
            "chartId": "recall_switch_driver",
            "layout": "full",
        },
        {
            "id": "uncertainty",
            "type": "markdown",
            "body": "## Paired Uncertainty\n\nツール差は同一case内で対応付け、95% CIはseedをclusterとしてbootstrapした。これにより同じseedから派生した5 scenarioを独立25標本として扱う擬似反復を避けた。",
            "sourceId": "paired_quality_source",
            "layout": "full",
        },
        {
            "id": "paired_table_block",
            "type": "table",
            "tableId": "paired_quality",
            "layout": "full",
        },
        {
            "id": "tradeoff",
            "type": "markdown",
            "body": (
                "## 性能ボトルネックはcontinuous-full phaseに局在する\n\n"
                f"continuous-full候補生成・選択phaseはMinTx assembly時間の{continuous_full_phase_share:.1%}を占める。"
                f"preciseはend-to-end {precise['end_to_end_seconds_mean']:.2f}秒で2×速度圏に入る一方、noisy productは"
                f"{mintx['end_to_end_seconds_mean']:.2f}秒。したがって全pipelineの小幅最適化では足りず、noisy chaseをcomponent単位で遅延起動し、候補探索の再走査を削る必要がある。"
            ),
            "sourceId": "case_tradeoff_source",
            "layout": "full",
        },
        {
            "id": "tradeoff_chart",
            "type": "chart",
            "chartId": "case_tradeoff",
            "layout": "full",
        },
        {
            "id": "tool_table_block",
            "type": "table",
            "tableId": "tool_scorecard",
            "layout": "full",
        },
        {
            "id": "public_validation",
            "type": "markdown",
            "body": "## 公開データ証拠はlegacy unitigsの参考値に限定する\n\nHomo sapiens（DRR001624）、Arabidopsis thaliana（DRR016127）、Danio rerio（DRR067136）の各20k paired readsを5回paired bootstrapした。ただしこの公開panelのMinTx行は旧runnerのunitigs/min-count=2であり、今回のproduct continuous-fullを検証していない。condition contrastも持たないため、製品既定の外的妥当性ではなく過去baselineとしてのみ読む。",
            "sourceId": "public_runs_source",
            "layout": "full",
        },
        {
            "id": "public_chart_block",
            "type": "chart",
            "chartId": "public_rank",
            "layout": "full",
        },
        {
            "id": "public_table_block",
            "type": "table",
            "tableId": "public_scorecard",
            "layout": "full",
        },
        {
            "id": "scope",
            "type": "markdown",
            "body": "## Scope, Data, and Metrics\n\nSynthetic panelは96 genes×3 isoforms、A/B各3 biological replicates、Gene-DE 19 genes、isoform-switch 15 genes。scenarioはclean、3′ degraded、low depth、high error、near-paralog ambiguity。主要指標はGene-DE MCC、switch AUPRC、log2FC concordance、Gene-DE FPR、direction reversal、end-to-end time/RSS。",
            "sourceId": "methods",
            "layout": "full",
        },
        {
            "id": "methodology",
            "type": "markdown",
            "body": "## Methodology\n\nApple M2 Max（arm64、12 logical CPUs、64 GiB、macOS 26.5.2）で実行。全toolで同一FASTQ、2 threads、k=25を使用。MinTx製品行はprimary-output=continuous-full、requested min-count=4、noisy product preset。matched unitigsは同じmin-count=4でcomponent presetをneutralにし、出力モード以外がgraph閾値を変えないようにした。assembly recordを25-mer evidenceでtruth transcriptへ写像し、同一Salmon設定で定量。Gene-DEはDESeq2（padj≤0.10かつ|log2FC|≥0.50）、switchは最大isoform proportion差≥0.20かつz≥2で呼び出した。",
            "sourceId": "methods",
            "layout": "full",
        },
        {
            "id": "versions_table_block",
            "type": "table",
            "tableId": "tool_versions",
            "layout": "full",
        },
        {
            "id": "limitations",
            "type": "markdown",
            "body": "## Limitations, Uncertainty, and Robustness\n\n本結果は小型で制御されたtranscriptome上のstress testであり、巨大genome、極端な反復、長鎖read、single-cell、実在する未知isoformを網羅しない。5 seedsのCIは広くなり得るため、閾値近傍は効果量とseed-cluster CIで読む。外部tool行は旧runを再利用し、MinTxだけを同じhardware・3-worker構成で再測定した。公開panelはlegacy unitigsのためproduct外的検証ではない。絶対時間は同時実行負荷の影響を受けるが、matched MinTx profilesは同一run内で測定した。",
            "layout": "full",
        },
        {
            "id": "qa",
            "type": "markdown",
            "body": "## Validation and QA\n\n共有前に、期待行数、重複、全tool完走、指標範囲、Gene-DE混同行列からのMCC/FPR再計算、resource値、public oracle同一性を独立スクリプトで検査した。",
            "sourceId": "qa_checks_source",
            "layout": "full",
        },
        {
            "id": "qa_table_block",
            "type": "table",
            "tableId": "qa_checks",
            "layout": "full",
        },
        {
            "id": "recommendations",
            "type": "markdown",
            "body": f"## Recommendations\n\n{recommendation}",
            "layout": "full",
        },
        {
            "id": "questions",
            "type": "markdown",
            "body": "## Further Questions\n\n1. high-errorでsolid-spectrum detectorが発火しない5ケースは、どのk-mer比・read error形状で見逃されるか。\n2. preciseにないnoisy候補のうち、switch AUPRCを実際に押し上げる最小subsetはどれか。\n3. continuous-fullの反復read/candidate走査をindex共有・component lazy evaluationで何割削れるか。\n4. product continuous-fullを公開condition contrast 2–3研究へ再投入したとき、syntheticの改善は再現するか。",
            "layout": "full",
        },
    ]


def technical_summary(
    acceptance: str,
    mintx: dict[str, object],
    unitigs: dict[str, object],
    precise: dict[str, object],
    best_mcc: dict[str, object],
    best_switch: dict[str, object],
    speed_gate: dict[str, str],
    continuous_full_phase_share: float,
) -> str:
    return (
        "## Technical Summary\n\n"
        f"事前基準の総合判定は **{acceptance}**。製品既定continuous-fullの25ケース平均はGene-DE MCC "
        f"{mintx['gene_de_mcc_mean']:.3f}（best: {best_mcc['tool']} {best_mcc['gene_de_mcc_mean']:.3f}）、"
        f"isoform-switch AUPRC {mintx['isoform_switch_auprc_mean']:.3f}（best: {best_switch['tool']} {best_switch['isoform_switch_auprc_mean']:.3f}）。"
        f"matched unitigs比でMCC +{mintx['gene_de_mcc_mean'] - unitigs['gene_de_mcc_mean']:.3f}、switch +{mintx['isoform_switch_auprc_mean'] - unitigs['isoform_switch_auprc_mean']:.3f}だが、"
        f"end-to-endは{unitigs['end_to_end_seconds_mean']:.2f}秒から{mintx['end_to_end_seconds_mean']:.2f}秒へ増えた。"
        f"品質フロンティア比較のspeedupは{speed_gate['observed']}xで逆転し、assembly時間の{continuous_full_phase_share:.1%}をcontinuous-full phaseが占める。"
        f"preciseは{precise['end_to_end_seconds_mean']:.2f}秒で2×速度圏にあるため、性能向上は可能だが、global noisy chaseを選択的にする設計変更が必要である。"
    )


def numeric_tool_row(row: dict[str, str]) -> dict[str, object]:
    fields = [
        "gene_de_mcc_mean",
        "isoform_switch_auprc_mean",
        "gene_de_false_positive_rate_mean",
        "effect_direction_reversal_rate_mean",
        "log2_fold_change_concordance_mean",
        "end_to_end_seconds_mean",
        "end_to_end_peak_rss_bytes_mean",
        "scientifically_noninferior_share",
        "pareto_share",
        "salmon_percent_mapped_mean_mean",
        "truth_assigned_quantified_read_fraction_mean",
        "assembly_eval_full_transcript_recall_mean",
        "assembly_eval_partial_or_full_recall_mean",
        "assembly_eval_kmer_precision_mean",
        "assembly_eval_kmer_recall_mean",
        "assembly_eval_path_chimeric_rate_mean",
        "assigned_truth_transcripts_mean",
        "mean_assigned_records_per_truth_transcript_mean",
    ]
    result: dict[str, object] = {
        "tool": row["tool"],
        "completed_cases": int(row["completed_cases"]),
    }
    for field in fields:
        result[field] = maybe_number(row.get(field, ""))
    rss = result["end_to_end_peak_rss_bytes_mean"]
    result["end_to_end_peak_rss_mib_mean"] = (
        rss / (1024 * 1024) if isinstance(rss, (int, float)) else None
    )
    return result


def numeric_scenario_row(row: dict[str, str]) -> dict[str, object]:
    result: dict[str, object] = {
        "tool": row["tool"],
        "scenario": row["scenario"],
        "cases": int(row["cases"]),
    }
    for field in (
        "gene_de_mcc_mean",
        "isoform_switch_auprc_mean",
        "gene_de_false_positive_rate_mean",
        "effect_direction_reversal_rate_mean",
        "log2_fold_change_concordance_mean",
        "end_to_end_seconds_mean",
        "end_to_end_peak_rss_bytes_mean",
        "assembly_eval_full_transcript_recall_mean",
        "truth_assigned_quantified_read_fraction_mean",
    ):
        result[field] = number(row[field])
    return result


def numeric_public_row(row: dict[str, str]) -> dict[str, object]:
    result: dict[str, object] = {
        "tool": row["tool"],
        "samples": int(row["samples"]),
        "bootstrap_rows": int(row["bootstrap_rows"]),
    }
    for field in (
        "abundance_rank_spearman_mean",
        "abundance_rank_spearman_min_sample",
        "abundance_rank_spearman_bootstrap_sd",
        "abundance_rank_spearman_between_sample_sd",
        "top_decile_overlap_mean",
        "reference_tpm_covered_fraction_mean",
        "salmon_percent_mapped_mean",
        "assembly_seconds_mean",
        "empty_assembly_samples",
    ):
        result[field] = number(row[field])
    result["assembly_peak_rss_mib_max"] = number(row["assembly_peak_rss_bytes_max"]) / (
        1024 * 1024
    )
    return result


def numeric_public_run(row: dict[str, str]) -> dict[str, object]:
    return {
        "sample_id": row["sample_id"],
        "scientific_name": row["scientific_name"],
        "accession": row["accession"],
        "tool": row["tool"],
        "bootstrap": int(row["bootstrap"]),
        "abundance_rank_spearman": number(row["abundance_rank_spearman"]),
        "top_decile_overlap": number(row["top_decile_overlap"]),
        "reference_tpm_covered_fraction": number(row["reference_tpm_covered_fraction"]),
        "truth_assigned_tpm_fraction": number(row["truth_assigned_tpm_fraction"]),
        "salmon_percent_mapped": number(row["salmon_percent_mapped"]),
        "reference_supported_transcripts": int(
            float(row["reference_supported_transcripts"])
        ),
    }


def number(value: object) -> float:
    return float(str(value))


def maybe_number(value: object) -> float | None:
    try:
        parsed = float(str(value))
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def mean_tool_field(
    rows: list[dict[str, str]], tool: str, field: str
) -> float:
    values = [
        number(row[field])
        for row in rows
        if row.get("tool") == tool and row.get("status") == "ok" and row.get(field)
    ]
    if not values:
        raise ValueError(f"no values for {tool}:{field}")
    return sum(values) / len(values)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    raise SystemExit(main())
