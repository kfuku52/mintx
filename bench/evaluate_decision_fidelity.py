#!/usr/bin/env python3
"""Evaluate downstream decision fidelity from Salmon quantifications."""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", required=True)
    parser.add_argument("--truth-gene-effects", required=True, type=Path)
    parser.add_argument("--truth-isoform-effects", required=True, type=Path)
    parser.add_argument("--design", required=True, type=Path)
    parser.add_argument("--assignments", required=True, type=Path)
    parser.add_argument("--quant-dir", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument(
        "--deseq2-script",
        type=Path,
        default=Path(__file__).with_name("run_decision_fidelity_deseq2.R"),
    )
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--per-gene-out", required=True, type=Path)
    parser.add_argument("--per-isoform-out", required=True, type=Path)
    parser.add_argument("--padj-threshold", type=float, default=0.10)
    parser.add_argument("--lfc-threshold", type=float, default=0.50)
    parser.add_argument("--switch-threshold", type=float, default=0.20)
    parser.add_argument("--switch-z-threshold", type=float, default=2.0)
    args = parser.parse_args(argv)

    args.outdir.mkdir(parents=True, exist_ok=True)
    design = read_tsv(args.design)
    truth_genes = {row["truth_gene"]: row for row in read_tsv(args.truth_gene_effects)}
    truth_isoform_rows = read_tsv(args.truth_isoform_effects)
    assignments = read_assignments(args.assignments)
    quant = load_quantifications(args.quant_dir, design, assignments)

    counts_path = args.outdir / "gene_counts.tsv"
    deseq_design_path = args.outdir / "deseq_design.tsv"
    deseq_path = args.outdir / "deseq2.tsv"
    write_gene_counts(counts_path, truth_genes, design, quant["gene_counts"])
    write_deseq_design(deseq_design_path, design)
    deseq_log = args.outdir / "deseq2.log"
    deseq_resource = run_timed(
        [
            args.rscript,
            str(args.deseq2_script),
            str(counts_path),
            str(deseq_design_path),
            str(deseq_path),
        ],
        deseq_log,
    )
    if deseq_resource["returncode"] != 0:
        raise RuntimeError(f"DESeq2 failed; see {deseq_log}")

    deseq = {row["gene_id"]: row for row in read_tsv(deseq_path)}
    per_gene = evaluate_genes(
        truth_genes,
        deseq,
        args.padj_threshold,
        args.lfc_threshold,
    )
    per_isoform, switch_statistics = evaluate_isoforms(
        truth_genes,
        truth_isoform_rows,
        design,
        quant["transcript_counts"],
    )
    for row in per_gene:
        switch = switch_statistics.get(
            row["truth_gene"], {"effect": 0.0, "z": 0.0, "score": 0.0}
        )
        row["estimated_switch_effect"] = format_float(switch["effect"])
        row["estimated_switch_z"] = format_float(switch["z"])
        row["estimated_switch_score"] = format_float(switch["score"])
        row["called_isoform_switch"] = int(
            switch["effect"] >= args.switch_threshold
            and switch["z"] >= args.switch_z_threshold
        )

    metrics = summarize_metrics(
        args.tool,
        per_gene,
        quant,
        assignments,
        deseq_resource,
        args,
    )
    write_tsv(args.per_gene_out, per_gene)
    write_tsv(args.per_isoform_out, per_isoform)
    write_metric_tsv(args.out, metrics)
    return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_assignments(path: Path) -> dict[str, dict[str, str]]:
    return {
        row["record_id"]: row
        for row in read_tsv(path)
        if row.get("assigned") == "1" and row.get("truth_gene")
    }


def load_quantifications(
    quant_dir: Path,
    design: list[dict[str, str]],
    assignments: dict[str, dict[str, str]],
) -> dict[str, object]:
    gene_counts: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    transcript_counts: dict[str, dict[str, float]] = defaultdict(
        lambda: defaultdict(float)
    )
    sample_stats: list[dict[str, float | str]] = []
    total_quantified = 0.0
    total_assigned = 0.0
    for sample in design:
        sample_id = sample["sample_id"]
        sample_dir = quant_dir / sample_id
        quant_path = sample_dir / "quant.sf"
        sample_quantified = 0.0
        sample_assigned = 0.0
        for row in read_tsv(quant_path):
            count = safe_float(row.get("NumReads"), 0.0)
            sample_quantified += count
            assignment = assignments.get(row["Name"])
            if not assignment:
                continue
            sample_assigned += count
            gene_counts[assignment["truth_gene"]][sample_id] += count
            transcript_counts[assignment["truth_transcript"]][sample_id] += count
        meta_path = sample_dir / "aux_info" / "meta_info.json"
        meta = json.loads(meta_path.read_text()) if meta_path.exists() else {}
        percent_mapped = safe_float(meta.get("percent_mapped"), math.nan)
        sample_stats.append(
            {
                "sample_id": sample_id,
                "percent_mapped": percent_mapped,
                "quantified_reads": sample_quantified,
                "truth_assigned_reads": sample_assigned,
            }
        )
        total_quantified += sample_quantified
        total_assigned += sample_assigned
    return {
        "gene_counts": gene_counts,
        "transcript_counts": transcript_counts,
        "sample_stats": sample_stats,
        "total_quantified_reads": total_quantified,
        "total_truth_assigned_reads": total_assigned,
    }


def write_gene_counts(
    path: Path,
    truth_genes: dict[str, dict[str, str]],
    design: list[dict[str, str]],
    counts: dict[str, dict[str, float]],
) -> None:
    sample_ids = [row["sample_id"] for row in design]
    rows = []
    for gene in sorted(truth_genes):
        row: dict[str, object] = {"gene_id": gene}
        row.update(
            {sample: counts.get(gene, {}).get(sample, 0.0) for sample in sample_ids}
        )
        rows.append(row)
    write_tsv(path, rows)


def write_deseq_design(path: Path, design: list[dict[str, str]]) -> None:
    rows = [
        {
            "sample_id": row["sample_id"],
            "condition": row["condition"],
            "replicate": row["replicate"],
        }
        for row in design
    ]
    write_tsv(path, rows)


def evaluate_genes(
    truth_genes: dict[str, dict[str, str]],
    deseq: dict[str, dict[str, str]],
    padj_threshold: float,
    lfc_threshold: float,
) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for gene in sorted(truth_genes):
        truth = truth_genes[gene]
        estimate = deseq.get(gene, {})
        estimated_lfc = safe_float(estimate.get("log2FoldChange"), 0.0)
        padj = safe_float(estimate.get("padj"), 1.0)
        truth_lfc = safe_float(truth.get("truth_log2_fold_change"), 0.0)
        is_de = int(truth.get("is_gene_de", "0"))
        called_de = int(padj < padj_threshold and abs(estimated_lfc) >= lfc_threshold)
        direction_correct = int(
            is_de == 1
            and estimated_lfc != 0
            and math.copysign(1.0, estimated_lfc) == math.copysign(1.0, truth_lfc)
        )
        rows.append(
            {
                "truth_gene": gene,
                "category": truth["category"],
                "is_gene_de": is_de,
                "is_isoform_switch": int(truth.get("is_isoform_switch", "0")),
                "truth_log2_fold_change": format_float(truth_lfc),
                "estimated_log2_fold_change": format_float(estimated_lfc),
                "base_mean": format_float(safe_float(estimate.get("baseMean"), 0.0)),
                "pvalue": format_float(safe_float(estimate.get("pvalue"), 1.0)),
                "padj": format_float(padj),
                "called_gene_de": called_de,
                "effect_direction_correct": direction_correct,
            }
        )
    return rows


def evaluate_isoforms(
    truth_genes: dict[str, dict[str, str]],
    truth_isoform_rows: list[dict[str, str]],
    design: list[dict[str, str]],
    transcript_counts: dict[str, dict[str, float]],
) -> tuple[list[dict[str, object]], dict[str, dict[str, float]]]:
    truth_by_gene_condition: dict[tuple[str, str], dict[str, float]] = defaultdict(dict)
    transcripts_by_gene: dict[str, set[str]] = defaultdict(set)
    for row in truth_isoform_rows:
        gene = row["truth_gene"]
        transcript = row["truth_transcript"]
        transcripts_by_gene[gene].add(transcript)
        truth_by_gene_condition[(gene, row["condition"])][transcript] = safe_float(
            row.get("mean_proportion"), 0.0
        )
    samples_by_condition: dict[str, list[str]] = defaultdict(list)
    for row in design:
        samples_by_condition[row["condition"]].append(row["sample_id"])

    rows: list[dict[str, object]] = []
    statistics_by_gene: dict[str, dict[str, float]] = {}
    for gene in sorted(truth_genes):
        transcripts = sorted(transcripts_by_gene[gene])
        estimated_proportions: dict[tuple[str, str], float] = {}
        estimated_z: dict[str, float] = {}
        per_sample_proportions: dict[tuple[str, str], list[float]] = {}
        per_sample_totals: dict[tuple[str, str], list[float]] = {}
        for condition, samples in samples_by_condition.items():
            per_sample: dict[str, list[float]] = {}
            sample_totals: dict[str, float] = {}
            for sample in samples:
                values = [
                    transcript_counts.get(transcript, {}).get(sample, 0.0)
                    for transcript in transcripts
                ]
                total = sum(values)
                sample_totals[sample] = total
                per_sample[sample] = [
                    value / total if total > 0 else 0.0 for value in values
                ]
            for index, transcript in enumerate(transcripts):
                values = [per_sample[sample][index] for sample in samples]
                estimated_proportions[(condition, transcript)] = statistics.fmean(
                    values
                )
                per_sample_proportions[(condition, transcript)] = values
                per_sample_totals[(condition, transcript)] = [
                    sample_totals[sample] for sample in samples
                ]
        effects: dict[str, float] = {}
        for transcript in transcripts:
            mean_a = estimated_proportions[("A", transcript)]
            mean_b = estimated_proportions[("B", transcript)]
            effect = abs(mean_b - mean_a)
            effects[transcript] = effect
            variance_terms = []
            for condition in ("A", "B"):
                proportions = per_sample_proportions[(condition, transcript)]
                totals = per_sample_totals[(condition, transcript)]
                between = (
                    statistics.variance(proportions) if len(proportions) > 1 else 0.0
                )
                sampling = statistics.fmean(
                    ((proportion * total + 0.5) / (total + 1.0))
                    * (1.0 - ((proportion * total + 0.5) / (total + 1.0)))
                    / (total + 1.0)
                    for proportion, total in zip(proportions, totals)
                )
                variance_terms.append((between + sampling) / len(proportions))
            estimated_z[transcript] = effect / math.sqrt(sum(variance_terms) + 1e-12)
        focal = max(
            transcripts,
            key=lambda transcript: effects[transcript] * estimated_z[transcript],
        )
        statistics_by_gene[gene] = {
            "effect": effects[focal],
            "z": estimated_z[focal],
            "score": effects[focal] * estimated_z[focal],
        }
        for transcript in transcripts:
            truth_a = truth_by_gene_condition[(gene, "A")].get(transcript, 0.0)
            truth_b = truth_by_gene_condition[(gene, "B")].get(transcript, 0.0)
            estimated_a = estimated_proportions[("A", transcript)]
            estimated_b = estimated_proportions[("B", transcript)]
            rows.append(
                {
                    "truth_gene": gene,
                    "truth_transcript": transcript,
                    "is_isoform_switch": truth_genes[gene]["is_isoform_switch"],
                    "truth_condition_a_proportion": format_float(truth_a),
                    "truth_condition_b_proportion": format_float(truth_b),
                    "truth_proportion_delta": format_float(truth_b - truth_a),
                    "estimated_condition_a_proportion": format_float(estimated_a),
                    "estimated_condition_b_proportion": format_float(estimated_b),
                    "estimated_proportion_delta": format_float(
                        estimated_b - estimated_a
                    ),
                    "estimated_switch_z": format_float(estimated_z[transcript]),
                    "estimated_switch_score": format_float(
                        abs(estimated_b - estimated_a) * estimated_z[transcript]
                    ),
                }
            )
    return rows, statistics_by_gene


def summarize_metrics(
    tool: str,
    per_gene: list[dict[str, object]],
    quant: dict[str, object],
    assignments: dict[str, dict[str, str]],
    deseq_resource: dict[str, object],
    args: argparse.Namespace,
) -> dict[str, object]:
    truth_de = [int(row["is_gene_de"]) for row in per_gene]
    called_de = [int(row["called_gene_de"]) for row in per_gene]
    truth_switch = [int(row["is_isoform_switch"]) for row in per_gene]
    switch_scores = [safe_float(row["estimated_switch_score"], 0.0) for row in per_gene]
    called_switch = [int(row["called_isoform_switch"]) for row in per_gene]
    truth_lfc = [safe_float(row["truth_log2_fold_change"], 0.0) for row in per_gene]
    estimated_lfc = [
        safe_float(row["estimated_log2_fold_change"], 0.0) for row in per_gene
    ]
    tp, fp, tn, fn = confusion(truth_de, called_de)
    stp, sfp, stn, sfn = confusion(truth_switch, called_switch)
    true_de_rows = [row for row in per_gene if int(row["is_gene_de"]) == 1]
    detected_true = [row for row in true_de_rows if int(row["called_gene_de"]) == 1]
    direction_correct = sum(
        int(row["effect_direction_correct"]) for row in detected_true
    )
    sample_stats = list(quant["sample_stats"])
    mapped = [
        float(row["percent_mapped"])
        for row in sample_stats
        if math.isfinite(float(row["percent_mapped"]))
    ]
    assigned_records_by_tx: dict[str, int] = defaultdict(int)
    for row in assignments.values():
        assigned_records_by_tx[row["truth_transcript"]] += 1
    quantified = float(quant["total_quantified_reads"])
    assigned_reads = float(quant["total_truth_assigned_reads"])
    return {
        "tool": tool,
        "status": "ok",
        "genes": len(per_gene),
        "true_gene_de": sum(truth_de),
        "called_gene_de": sum(called_de),
        "gene_de_tp": tp,
        "gene_de_fp": fp,
        "gene_de_tn": tn,
        "gene_de_fn": fn,
        "gene_de_mcc": format_float(matthews(tp, fp, tn, fn)),
        "gene_de_precision": format_float(ratio(tp, tp + fp)),
        "gene_de_recall": format_float(ratio(tp, tp + fn)),
        "gene_de_false_positive_rate": format_float(ratio(fp, fp + tn)),
        "effect_direction_accuracy": format_float(
            ratio(direction_correct, len(detected_true))
        ),
        "effect_direction_reversal_rate": format_float(
            ratio(len(detected_true) - direction_correct, len(detected_true))
        ),
        "log2_fold_change_concordance": format_float(
            concordance_correlation(truth_lfc, estimated_lfc)
        ),
        "log2_fold_change_spearman": format_float(spearman(truth_lfc, estimated_lfc)),
        "true_isoform_switch": sum(truth_switch),
        "called_isoform_switch": sum(called_switch),
        "isoform_switch_tp": stp,
        "isoform_switch_fp": sfp,
        "isoform_switch_tn": stn,
        "isoform_switch_fn": sfn,
        "isoform_switch_mcc": format_float(matthews(stp, sfp, stn, sfn)),
        "isoform_switch_auprc": format_float(
            average_precision(truth_switch, switch_scores)
        ),
        "salmon_percent_mapped_mean": format_float(
            statistics.fmean(mapped) if mapped else math.nan
        ),
        "salmon_percent_mapped_min": format_float(min(mapped) if mapped else math.nan),
        "truth_assigned_quantified_read_fraction": format_float(
            ratio(assigned_reads, quantified)
        ),
        "quantified_reads": format_float(quantified),
        "truth_assigned_quantified_reads": format_float(assigned_reads),
        "assigned_assembly_records": len(assignments),
        "assigned_truth_transcripts": len(assigned_records_by_tx),
        "mean_assigned_records_per_truth_transcript": format_float(
            statistics.fmean(assigned_records_by_tx.values())
            if assigned_records_by_tx
            else 0.0
        ),
        "deseq2_seconds": format_float(float(deseq_resource["seconds"])),
        "deseq2_peak_rss_bytes": deseq_resource.get("peak_rss_bytes", ""),
        "padj_threshold": args.padj_threshold,
        "lfc_threshold": args.lfc_threshold,
        "switch_threshold": args.switch_threshold,
        "switch_z_threshold": args.switch_z_threshold,
    }


def confusion(truth: list[int], called: list[int]) -> tuple[int, int, int, int]:
    tp = sum(t == 1 and c == 1 for t, c in zip(truth, called))
    fp = sum(t == 0 and c == 1 for t, c in zip(truth, called))
    tn = sum(t == 0 and c == 0 for t, c in zip(truth, called))
    fn = sum(t == 1 and c == 0 for t, c in zip(truth, called))
    return tp, fp, tn, fn


def matthews(tp: int, fp: int, tn: int, fn: int) -> float:
    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return (tp * tn - fp * fn) / denominator if denominator else 0.0


def average_precision(labels: list[int], scores: list[float]) -> float:
    positives = sum(labels)
    if positives == 0:
        return math.nan
    grouped: dict[float, list[int]] = defaultdict(list)
    for label, score in zip(labels, scores):
        grouped[score].append(label)
    tp = 0
    seen = 0
    ap = 0.0
    for score in sorted(grouped, reverse=True):
        group = grouped[score]
        group_tp = sum(group)
        tp += group_tp
        seen += len(group)
        ap += (group_tp / positives) * (tp / seen)
    return ap


def concordance_correlation(left: list[float], right: list[float]) -> float:
    if len(left) != len(right) or not left:
        return math.nan
    mean_left = statistics.fmean(left)
    mean_right = statistics.fmean(right)
    var_left = statistics.fmean((value - mean_left) ** 2 for value in left)
    var_right = statistics.fmean((value - mean_right) ** 2 for value in right)
    covariance = statistics.fmean(
        (a - mean_left) * (b - mean_right) for a, b in zip(left, right)
    )
    denominator = var_left + var_right + (mean_left - mean_right) ** 2
    return 2 * covariance / denominator if denominator else 0.0


def spearman(left: list[float], right: list[float]) -> float:
    return pearson(ranks(left), ranks(right))


def ranks(values: list[float]) -> list[float]:
    indexed = sorted(enumerate(values), key=lambda pair: pair[1])
    result = [0.0] * len(values)
    index = 0
    while index < len(indexed):
        end = index + 1
        while end < len(indexed) and indexed[end][1] == indexed[index][1]:
            end += 1
        rank = (index + 1 + end) / 2.0
        for original, _ in indexed[index:end]:
            result[original] = rank
        index = end
    return result


def pearson(left: list[float], right: list[float]) -> float:
    if len(left) != len(right) or not left:
        return math.nan
    mean_left = statistics.fmean(left)
    mean_right = statistics.fmean(right)
    numerator = sum((a - mean_left) * (b - mean_right) for a, b in zip(left, right))
    denominator = math.sqrt(
        sum((a - mean_left) ** 2 for a in left)
        * sum((b - mean_right) ** 2 for b in right)
    )
    return numerator / denominator if denominator else 0.0


def ratio(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else 0.0


def run_timed(cmd: list[str], log: Path) -> dict[str, object]:
    time_bin = Path("/usr/bin/time")
    prefix = (
        [str(time_bin), "-l"] if sys.platform == "darwin" else [str(time_bin), "-v"]
    )
    start = time.perf_counter()
    with log.open("w") as handle:
        handle.write("$ " + " ".join(prefix + cmd) + "\n")
        handle.flush()
        proc = subprocess.run(
            prefix + cmd, stdout=handle, stderr=subprocess.STDOUT, text=True
        )
    seconds = time.perf_counter() - start
    return {
        "seconds": seconds,
        "returncode": proc.returncode,
        "peak_rss_bytes": parse_peak_rss(log),
    }


def parse_peak_rss(log: Path) -> str:
    for line in log.read_text(errors="replace").splitlines():
        stripped = line.strip()
        lower = stripped.lower()
        if "maximum resident set size" not in lower:
            continue
        if ":" in stripped:
            value = stripped.rsplit(":", 1)[-1].strip()
            return str(int(value) * 1024)
        return stripped.split()[0]
    return ""


def safe_float(value: object, default: float) -> float:
    try:
        parsed = float(str(value))
    except (TypeError, ValueError):
        return default
    return parsed if math.isfinite(parsed) else default


def format_float(value: float) -> str:
    if not math.isfinite(value):
        return ""
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"cannot write empty TSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_metric_tsv(path: Path, metrics: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in metrics.items():
            writer.writerow([key, value])


if __name__ == "__main__":
    raise SystemExit(main())
