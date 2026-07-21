#!/usr/bin/env python3
"""Build a portable technical-report artifact for the real RNA-seq benchmark."""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import json
import sqlite3
from pathlib import Path


ORDER = ["mintx-standard", "mintx-compact", "rnaspades", "rnabloom", "translig"]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    rows = [numeric(row) for row in read_tsv(root / "metrics" / "comparison_full.tsv")]
    rows.sort(key=lambda row: ORDER.index(str(row["tool"])))
    by_tool = {str(row["tool"]): row for row in rows}
    if list(by_tool) != ORDER:
        raise SystemExit(f"unexpected tools: {list(by_tool)}")

    fastest = min(rows, key=lambda row: float(row["assembly_seconds"]))
    lowest_ram = min(rows, key=lambda row: float(row["peak_ram_gib"]))
    best_busco = max(rows, key=lambda row: float(row["busco_complete_percent"]))
    best_recall = max(rows, key=lambda row: float(row["expressed_90_recall"]))
    fewest = min(rows, key=lambda row: int(row["total_sequences"]))
    mintx = by_tool["mintx-standard"]
    translig = by_tool["translig"]
    rnaspades = by_tool["rnaspades"]
    generated_at = dt.datetime.now(dt.timezone.utc).replace(microsecond=0).isoformat()
    headline = [{
        "sample": "DRR016127 / 1,000,000 read pairs",
        "best_busco_tool": best_busco["display_name"],
        "best_busco": best_busco["busco_complete_percent"],
        "best_recall_tool": best_recall["display_name"],
        "best_recall": best_recall["expressed_90_recall"],
        "fastest_tool": fastest["display_name"],
        "fastest_seconds": fastest["assembly_seconds"],
        "lowest_ram_tool": lowest_ram["display_name"],
        "lowest_ram_gib": lowest_ram["peak_ram_gib"],
        "fewest_sequences_tool": fewest["display_name"],
        "fewest_sequences": fewest["total_sequences"],
        "mintx_busco": mintx["busco_complete_percent"],
        "mintx_recall": mintx["expressed_90_recall"],
        "mintx_ram_gib": mintx["peak_ram_gib"],
        "mintx_chimera_rate": mintx["strict_chimera_candidate_rate"],
    }]

    datasets = {"headline": headline, "comparison": rows}
    sqlite_path = args.out.parent / "report_sources.sqlite"
    write_sqlite(sqlite_path, datasets)
    sources = build_sources(root, sqlite_path, generated_at)
    manifest = {
        "version": 1,
        "surface": "report",
        "title": "実RNA-seqでのde novo transcriptome assembly比較",
        "description": "Arabidopsis DRR016127の100万paired readsを用いたMinTxと外部assemblerの資源・回収率・キメラ・BUSCO比較。",
        "generatedAt": generated_at,
        "sources": sources,
        "cards": build_cards(),
        "charts": build_charts(),
        "tables": build_tables(),
        "blocks": build_blocks(mintx, translig, rnaspades),
    }
    artifact = {
        "surface": "report",
        "manifest": manifest,
        "snapshot": {
            "version": 1,
            "generatedAt": generated_at,
            "status": "ready",
            "datasets": datasets,
        },
        "sources": sources,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(artifact, ensure_ascii=False, indent=2) + "\n")
    print(args.out)
    return 0


def build_sources(root: Path, sqlite_path: Path, generated_at: str) -> list[dict[str, object]]:
    rel = root.relative_to(Path.cwd()) if root.is_relative_to(Path.cwd()) else root.name
    sqlite_rel = (
        sqlite_path.resolve().relative_to(Path.cwd())
        if sqlite_path.resolve().is_relative_to(Path.cwd())
        else sqlite_path.name
    )
    return [
        {
            "id": "headline_source",
            "label": "Headline benchmark results",
            "path": str(sqlite_rel),
            "query": {
                "language": "sql",
                "engine": "sqlite",
                "sql": "SELECT * FROM headline",
                "executed_at": generated_at,
                "description": "検証済み比較表から算出したheadline extremaとMinTx値。",
                "tables_used": ["headline"],
                "filters": ["same five completed assemblers"],
                "metric_definitions": ["Best/lowest extrema are calculated across the five completed rows."],
            },
        },
        {
            "id": "comparison_source",
            "label": "Validated real-RNA-seq benchmark comparison",
            "path": str(sqlite_rel),
            "query": {
                "language": "sql",
                "engine": "sqlite",
                "sql": "SELECT * FROM comparison",
                "executed_at": generated_at,
                "description": "同一FASTQ・同一参照・同一BUSCO系統で測定した5 assemblerの結合済み指標。",
                "tables_used": ["assembler_resources.tsv", "assembly_quality.tsv", "busco.tsv"],
                "filters": ["status=ok", "1,000,000 normalized paired reads", "8 threads", "embryophyta_odb12.2"],
                "metric_definitions": [
                    "Expressed 90% recall: common Salmon reference TPM>=1 subsetのうち、1本以上のassembly alignmentが参照長の90%以上を覆う割合。",
                    "Strict chimera candidate: genome上の高品質な2本の非重複alignmentが別染色体または1 Mb超離れるassembly sequence。",
                    "BUSCO C=S+D; lineage embryophyta_odb12.2, n=1658, transcriptome mode。",
                ],
            },
        },
        {
            "id": "methods_source",
            "label": "Benchmark implementation and provenance",
            "path": "bench/evaluate_real_rnaseq_assemblies.py",
            "query": {
                "language": "python",
                "executed_at": generated_at,
                "description": "runner、quality evaluator、BUSCO runner、summarizerをbench/に保存。",
                "tables_used": [
                    "bench/run_real_rnaseq_assemblers.py",
                    "bench/evaluate_real_rnaseq_assemblies.py",
                    "bench/run_real_rnaseq_busco.py",
                    "bench/summarize_real_rnaseq_benchmark.py",
                ],
            },
        },
        {
            "id": "ena_source",
            "label": "ENA run DRR016127",
            "path": "https://www.ebi.ac.uk/ena/browser/view/DRR016127",
            "query": {
                "language": "metadata",
                "executed_at": generated_at,
                "description": "Arabidopsis thaliana paired-end transcriptomic run metadata。",
                "tables_used": ["DRR016127"],
            },
        },
    ]


def build_cards() -> list[dict[str, object]]:
    return [
        {
            "id": "busco_card",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "保存植物遺伝子1,658個に対する完全BUSCO。",
            "metrics": [
                {"label": "Best BUSCO C", "field": "best_busco", "format": "number", "unit": "%"},
                {"label": "Tool", "field": "best_busco_tool"},
            ],
        },
        {
            "id": "recall_card",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "TPM>=1参照集合に対する90%長回収率。",
            "metrics": [
                {"label": "Best expressed 90% recall", "field": "best_recall", "format": "percent"},
                {"label": "Tool", "field": "best_recall_tool"},
            ],
        },
        {
            "id": "runtime_card",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "同一マシン・逐次実行のassembly wall time。",
            "metrics": [
                {"label": "Fastest", "field": "fastest_seconds", "format": "number", "unit": "s"},
                {"label": "Tool", "field": "fastest_tool"},
            ],
        },
        {
            "id": "ram_card",
            "dataset": "headline",
            "sourceId": "headline_source",
            "description": "プロセスtreeを含む最大resident memory。",
            "metrics": [
                {"label": "Lowest peak RAM", "field": "lowest_ram_gib", "format": "number", "unit": "GiB"},
                {"label": "Tool", "field": "lowest_ram_tool"},
            ],
        },
    ]


def build_charts() -> list[dict[str, object]]:
    tool_x = {"field": "display_name", "type": "nominal", "label": "Assembler"}
    return [
        {
            "id": "busco_chart",
            "title": "BUSCO complete score",
            "subtitle": "embryophyta_odb12.2, n=1,658。Cはsingle-copyとduplicatedの和。",
            "intent": "comparison",
            "type": "bar",
            "dataset": "comparison",
            "sourceId": "comparison_source",
            "encodings": {
                "x": tool_x,
                "y": {"field": "busco_complete_percent", "type": "quantitative", "label": "BUSCO C (%)"},
                "tooltip": [
                    {"field": "busco_single_percent", "label": "S (%)", "type": "quantitative"},
                    {"field": "busco_duplicated_percent", "label": "D (%)", "type": "quantitative"},
                    {"field": "busco_fragmented_percent", "label": "F (%)", "type": "quantitative"},
                    {"field": "busco_missing_percent", "label": "M (%)", "type": "quantitative"},
                ],
            },
            "settings": {"showValues": True},
            "layout": "full",
        },
        {
            "id": "recall_chart",
            "title": "発現参照transcriptの90%長回収",
            "subtitle": "全tool共通のTAIR10 cDNA + Salmon TPM>=1分母（19,691 transcripts）。",
            "intent": "comparison",
            "type": "bar",
            "dataset": "comparison",
            "sourceId": "comparison_source",
            "encodings": {
                "x": tool_x,
                "y": {"field": "expressed_90_recall_percent", "type": "quantitative", "label": "90% recall (%)"},
                "tooltip": [
                    {"field": "expressed_90_recovered", "label": "Recovered", "type": "quantitative"},
                    {"field": "remap_mate_percent", "label": "Mapped mates (%)", "type": "quantitative"},
                    {"field": "strict_chimera_candidate_sequences", "label": "Strict chimera candidates", "type": "quantitative"},
                ],
            },
            "settings": {"showValues": True},
            "layout": "full",
        },
    ]


def build_tables() -> list[dict[str, object]]:
    return [
        {
            "id": "assembly_table",
            "title": "Assembly and resource comparison",
            "subtitle": "MinTx compactは標準runのk-stage再利用からfair E2E時間を再構成。",
            "dataset": "comparison",
            "sourceId": "comparison_source",
            "density": "dense",
            "columns": columns([
                ("display_name", "Tool", "text"),
                ("assembly_seconds", "Time (s)", "number"),
                ("peak_ram_gib", "Peak RAM (GiB)", "number"),
                ("peak_work_gib", "Peak work (GiB)", "number"),
                ("total_sequences", "Sequences", "number"),
                ("total_bases", "Bases", "number"),
                ("n50", "N50", "number"),
                ("n90", "N90", "number"),
                ("nonredundant_sequences", "Nonredundant", "number"),
                ("longest_per_gene_sequences", "Longest/gene count", "number"),
                ("longest_per_gene_n50", "Longest/gene N50", "number"),
            ]),
        },
        {
            "id": "quality_table",
            "title": "Biological quality and BUSCO comparison",
            "subtitle": "キメラは厳格閾値の候補数。候補率・remap・recallは%表示。",
            "dataset": "comparison",
            "sourceId": "comparison_source",
            "density": "dense",
            "columns": columns([
                ("display_name", "Tool", "text"),
                ("reference_90_recovered", "All-ref 90%", "number"),
                ("reference_90_recall_percent", "All-ref recall (%)", "number"),
                ("expressed_90_recovered", "Expressed 90%", "number"),
                ("expressed_90_recall_percent", "Expressed recall (%)", "number"),
                ("remap_mate_percent", "Mate remap (%)", "number"),
                ("remap_pair_both_percent", "Both-pair remap (%)", "number"),
                ("strict_chimera_candidate_sequences", "Strict chimera", "number"),
                ("strict_chimera_candidate_rate_percent", "Strict chimera (%)", "number"),
                ("busco_complete_percent", "BUSCO C", "number"),
                ("busco_single_percent", "S", "number"),
                ("busco_duplicated_percent", "D", "number"),
                ("busco_fragmented_percent", "F", "number"),
                ("busco_missing_percent", "M", "number"),
                ("busco_n", "n", "number"),
            ]),
        },
    ]


def build_blocks(mintx: dict[str, object], translig: dict[str, object], rnaspades: dict[str, object]) -> list[dict[str, object]]:
    return [
        {"id": "title", "type": "markdown", "body": "# 実RNA-seqでのde novo transcriptome assembly比較", "layout": "full"},
        {
            "id": "summary",
            "type": "markdown",
            "body": (
                "## Technical Summary\n\n"
                "64 GiB Mac Studioに対して、DRR016127から固定seedで100万paired readsを抽出した。"
                f"この条件ではrnaSPAdesが発現参照90%回収 {float(rnaspades['expressed_90_recall']):.2%}で最大、"
                f"TransLiGが{int(translig['total_sequences']):,}配列で最小だった。MinTx standardはBUSCO C "
                f"{float(mintx['busco_complete_percent']):.1f}%、発現参照90%回収 {float(mintx['expressed_90_recall']):.2%}、"
                f"最大RAM {float(mintx['peak_ram_gib']):.2f} GiBで、この実データでは競合に届かない。"
                "MinTxの高いN50は多数のgenome split-alignment候補を伴うため、連続性の優位とは解釈しない。"
            ),
            "sourceId": "comparison_source",
            "layout": "full",
        },
        {"id": "cards", "type": "metric-strip", "cardIds": ["busco_card", "recall_card", "runtime_card", "ram_card"], "layout": "full"},
        {"id": "assembly_heading", "type": "markdown", "body": "## Assembly performance", "layout": "full"},
        {"id": "assembly", "type": "table", "tableId": "assembly_table", "layout": "full"},
        {"id": "quality_heading", "type": "markdown", "body": "## Biological quality", "layout": "full"},
        {"id": "busco", "type": "chart", "chartId": "busco_chart", "layout": "full"},
        {"id": "recall", "type": "chart", "chartId": "recall_chart", "layout": "full"},
        {"id": "quality", "type": "table", "tableId": "quality_table", "layout": "full"},
        {
            "id": "methods",
            "type": "markdown",
            "body": (
                "## Data and methodology\n\n"
                "データはArabidopsis thaliana seedling salt-stress RNA-seq DRR016127。公開run 12,516,488 pairsから"
                "固定seedで1,000,000 normalized pairsを使用した。Apple M2 Max（12 CPU、64 GiB）で各toolを逐次8-thread実行。"
                "90%回収はminimap2 cDNA alignment、remapはBowtie2、キメラ候補はTAIR10 genomeへのsplit alignment、"
                "BUSCOはv6.0.0 transcriptome mode / embryophyta_odb12.2（n=1,658）。"
            ),
            "sourceId": "methods_source",
            "layout": "full",
        },
        {
            "id": "limitations",
            "type": "markdown",
            "body": (
                "## Limitations\n\n"
                "単一run・100万pairの外的妥当性試験であり、生物種、組織、depthを跨ぐ順位の保証ではない。"
                "SRA Liteはbase identityを保持するがqualityは簡略化される。参照全体90%回収は未発現transcriptを分母に含むため、"
                "TPM>=1の共通発現subsetを主要値とした。BUSCOは保存遺伝子完全性であり、isoform正確性やキメラを直接測らない。"
                "Switch AUPRCとGene-DE MCCは単一sampleにtruth/replicate contrastがないため算出不能。Trinityは100k-pair pilotでも"
                "3時間超見込みとなり停止したため、未完走を0点扱いせず比較表から除外した。"
            ),
            "layout": "full",
        },
        {
            "id": "recommendation",
            "type": "markdown",
            "body": (
                "## Recommendation\n\n"
                "次の改善優先度は出力圧縮ではなく、(1) read orientationとpath validationの再監査、"
                "(2) genome跨ぎ相当のunsupported bridge除去、(3) 発現参照の完全長回収を守るcomponent-local path scoring、"
                "(4) k-stageのメモリ共有である。受入ゲートはBUSCO Cと発現90%回収を上げつつ、strict chimera候補率を"
                "RNA-Bloom/rnaSPAdes水準へ下げ、最大RAMを8 GiB未満にすること。"
            ),
            "sourceId": "comparison_source",
            "layout": "full",
        },
    ]


def numeric(row: dict[str, str]) -> dict[str, object]:
    integers = {
        "total_sequences", "total_bases", "n50", "n90", "max_length",
        "nonredundant_sequences", "longest_per_gene_sequences", "longest_per_gene_n50",
        "reference_90_recovered", "expressed_tpm1_transcripts", "expressed_90_recovered",
        "chimera_candidate_sequences", "strict_chimera_candidate_sequences",
        "ultra_chimera_candidate_sequences", "busco_n",
    }
    text_fields = {"tool", "display_name", "status", "busco_lineage", "version"}
    result: dict[str, object] = {}
    for key, value in row.items():
        if key in text_fields:
            result[key] = value
        elif key in integers:
            result[key] = int(value)
        else:
            result[key] = float(value)
    for field in ("reference_90_recall", "expressed_90_recall", "remap_mate_rate", "remap_pair_both_rate", "strict_chimera_candidate_rate"):
        result[field + "_percent"] = 100.0 * float(result[field])
    return result


def columns(items: list[tuple[str, str, str]]) -> list[dict[str, str]]:
    return [{"field": field, "label": label, "type": kind} for field, label, kind in items]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_sqlite(path: Path, datasets: dict[str, list[dict[str, object]]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with sqlite3.connect(path) as connection:
        for name, rows in datasets.items():
            fields = list(rows[0])
            connection.execute(f'DROP TABLE IF EXISTS "{name}"')
            definitions = []
            for field in fields:
                values = [row[field] for row in rows if row[field] is not None]
                kind = "REAL" if values and all(isinstance(value, (int, float)) for value in values) else "TEXT"
                definitions.append(f'"{field}" {kind}')
            connection.execute(f'CREATE TABLE "{name}" ({", ".join(definitions)})')
            placeholders = ", ".join("?" for _ in fields)
            connection.executemany(
                f'INSERT INTO "{name}" VALUES ({placeholders})',
                [tuple(row[field] for field in fields) for row in rows],
            )


if __name__ == "__main__":
    raise SystemExit(main())
