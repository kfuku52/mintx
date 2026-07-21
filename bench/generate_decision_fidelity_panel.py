#!/usr/bin/env python3
"""Generate a paired-condition RNA-seq panel for decision-fidelity benchmarks.

The panel holds transcript sequence and gene membership fixed within a case,
then varies expression between conditions A and B.  The intended decisions are
gene-level differential expression and gene-total-preserving isoform switches.
"""

from __future__ import annotations

import argparse
import csv
import math
import random
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


SCENARIOS = {
    "clean": {
        "fragments": "normal",
        "positional_bias": "uniform",
        "degradation_strength": 0.0,
        "error_rate": 0.003,
        "ambiguity": False,
    },
    "degraded": {
        "fragments": "normal",
        "positional_bias": "exponential-3prime",
        "degradation_strength": 4.0,
        "error_rate": 0.003,
        "ambiguity": False,
    },
    "low_depth": {
        "fragments": "low",
        "positional_bias": "uniform",
        "degradation_strength": 0.0,
        "error_rate": 0.003,
        "ambiguity": False,
    },
    "high_error": {
        "fragments": "normal",
        "positional_bias": "uniform",
        "degradation_strength": 0.0,
        "error_rate": 0.02,
        "ambiguity": False,
    },
    "ambiguity": {
        "fragments": "normal",
        "positional_bias": "uniform",
        "degradation_strength": 0.0,
        "error_rate": 0.003,
        "ambiguity": True,
    },
}


@dataclass(frozen=True)
class FastaRecord:
    name: str
    header: str
    sequence: str
    gene: str


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--mintx-bin", default="target/release/mintx")
    parser.add_argument("--seeds", default="1,2,3,4,5")
    parser.add_argument(
        "--scenarios",
        default=",".join(SCENARIOS),
        help=f"comma-separated subset of: {','.join(SCENARIOS)}",
    )
    parser.add_argument("--genes", type=int, default=96)
    parser.add_argument("--isoforms-per-gene", type=int, default=3)
    parser.add_argument("--exons-per-gene", type=int, default=6)
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--fragments", type=int, default=8000)
    parser.add_argument("--low-depth-fragments", type=int, default=2000)
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--frag-mean", type=int, default=240)
    parser.add_argument("--expression-dynamic-range", type=float, default=128.0)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)

    seeds = parse_int_list(args.seeds)
    scenarios = parse_scenarios(args.scenarios)
    validate_args(args, seeds, scenarios)
    args.outdir.mkdir(parents=True, exist_ok=True)

    manifest_rows: list[dict[str, object]] = []
    for seed in seeds:
        seed_dir = args.outdir / f"seed{seed}"
        seed_dir.mkdir(parents=True, exist_ok=True)
        base_truth = seed_dir / "base.transcripts.fa"
        ensure_base_truth(args, seed, base_truth)
        base_records = read_fasta(base_truth)
        gene_map = gene_map_from_records(base_records)
        if len(gene_map) != args.genes * args.isoforms_per_gene:
            raise RuntimeError(
                f"expected {args.genes * args.isoforms_per_gene} transcripts, "
                f"found {len(gene_map)} in {base_truth}"
            )

        for scenario_index, scenario in enumerate(scenarios):
            case_id = f"seed{seed}_{scenario}"
            case_dir = args.outdir / case_id
            case_dir.mkdir(parents=True, exist_ok=True)
            truth_path = case_dir / "truth.transcripts.fa"
            records = (
                make_ambiguity_records(base_records, seed)
                if SCENARIOS[scenario]["ambiguity"]
                else base_records
            )
            write_fasta(truth_path, records)
            gene_map_path = case_dir / "gene_map.tsv"
            write_gene_map(gene_map_path, records)

            rng = random.Random(seed * 1_000_003 + scenario_index * 10_007)
            base_weights = make_base_weights(
                records,
                args.expression_dynamic_range,
                rng,
            )
            gene_totals: dict[str, float] = defaultdict(float)
            for record in records:
                gene_totals[record.gene] += base_weights[record.name]
            categories = assign_gene_categories(
                sorted({r.gene for r in records}),
                rng,
                gene_totals,
            )
            sample_rows, sample_weights = generate_samples(
                args,
                case_dir,
                truth_path,
                gene_map_path,
                records,
                categories,
                base_weights,
                seed,
                scenario_index,
                scenario,
            )
            design_path = case_dir / "design.tsv"
            write_tsv(design_path, sample_rows)
            truth_effects_path = case_dir / "truth_gene_effects.tsv"
            truth_isoforms_path = case_dir / "truth_isoform_effects.tsv"
            write_truth_effects(
                truth_effects_path,
                truth_isoforms_path,
                records,
                categories,
                sample_rows,
                sample_weights,
            )
            pool_left = case_dir / "pool_1.fq"
            pool_right = case_dir / "pool_2.fq"
            concatenate([Path(str(row["left"])) for row in sample_rows], pool_left)
            concatenate([Path(str(row["right"])) for row in sample_rows], pool_right)

            manifest_rows.append(
                {
                    "case_id": case_id,
                    "seed": seed,
                    "scenario": scenario,
                    "truth": truth_path,
                    "gene_map": gene_map_path,
                    "design": design_path,
                    "pool_left": pool_left,
                    "pool_right": pool_right,
                    "truth_gene_effects": truth_effects_path,
                    "truth_isoform_effects": truth_isoforms_path,
                    "samples": len(sample_rows),
                    "fragments_per_sample": sample_rows[0]["fragments"],
                    "transcripts": len(records),
                    "genes": len({record.gene for record in records}),
                }
            )

    manifest_path = args.outdir / "manifest.tsv"
    write_tsv(manifest_path, manifest_rows)
    print(manifest_path)
    return 0


def validate_args(
    args: argparse.Namespace,
    seeds: list[int],
    scenarios: list[str],
) -> None:
    if not seeds:
        raise SystemExit("--seeds must contain at least one integer")
    if not scenarios:
        raise SystemExit("--scenarios must contain at least one scenario")
    if args.genes < 20:
        raise SystemExit("--genes must be at least 20 for stable decision classes")
    if args.isoforms_per_gene < 2:
        raise SystemExit("--isoforms-per-gene must be at least 2")
    if args.replicates < 2:
        raise SystemExit("--replicates must be at least 2")
    if args.fragments <= 0 or args.low_depth_fragments <= 0:
        raise SystemExit("fragment counts must be positive")
    if args.expression_dynamic_range < 1:
        raise SystemExit("--expression-dynamic-range must be >= 1")


def parse_int_list(value: str) -> list[int]:
    return [int(item) for item in value.split(",") if item.strip()]


def parse_scenarios(value: str) -> list[str]:
    scenarios = [item.strip() for item in value.split(",") if item.strip()]
    unknown = sorted(set(scenarios) - set(SCENARIOS))
    if unknown:
        raise SystemExit(f"unknown scenarios: {','.join(unknown)}")
    return scenarios


def ensure_base_truth(args: argparse.Namespace, seed: int, path: Path) -> None:
    if path.exists() and not args.force:
        return
    prefix = path.parent / "base"
    cmd = [
        args.mintx_bin,
        "simulate",
        "-o",
        str(prefix),
        "--model",
        "isoform",
        "--genes",
        str(args.genes),
        "--isoforms-per-gene",
        str(args.isoforms_per_gene),
        "--exons-per-gene",
        str(args.exons_per_gene),
        "--exon-len-min",
        "100",
        "--exon-len-max",
        "180",
        "--fragments",
        "1",
        "--read-len",
        str(args.read_len),
        "--frag-mean",
        str(args.frag_mean),
        "--seed",
        str(seed),
    ]
    run(cmd)


def generate_samples(
    args: argparse.Namespace,
    case_dir: Path,
    truth_path: Path,
    gene_map_path: Path,
    records: list[FastaRecord],
    categories: dict[str, dict[str, object]],
    base_weights: dict[str, float],
    seed: int,
    scenario_index: int,
    scenario: str,
) -> tuple[list[dict[str, object]], dict[str, dict[str, float]]]:
    sample_rows: list[dict[str, object]] = []
    all_weights: dict[str, dict[str, float]] = {}
    scenario_spec = SCENARIOS[scenario]
    fragments = (
        args.low_depth_fragments
        if scenario_spec["fragments"] == "low"
        else args.fragments
    )

    for condition_index, condition in enumerate(("A", "B")):
        for replicate in range(1, args.replicates + 1):
            sample_id = f"{condition}{replicate}"
            sample_dir = case_dir / "samples" / sample_id
            sample_dir.mkdir(parents=True, exist_ok=True)
            expression_path = sample_dir / "expression.tsv"
            sample_seed = (
                seed * 1_000_003
                + scenario_index * 10_007
                + condition_index * 101
                + replicate
            )
            weights = perturb_weights(
                records,
                categories,
                base_weights,
                condition,
                random.Random(sample_seed),
            )
            write_expression(expression_path, weights)
            prefix = sample_dir / "reads"
            cmd = [
                args.mintx_bin,
                "simulate",
                "-o",
                str(prefix),
                "--transcript-fasta",
                str(truth_path),
                "--gene-map",
                str(gene_map_path),
                "--expression-tsv",
                str(expression_path),
                "--fragments",
                str(fragments),
                "--read-len",
                str(args.read_len),
                "--frag-mean",
                str(args.frag_mean),
                "--positional-bias",
                str(scenario_spec["positional_bias"]),
                "--degradation-strength",
                str(scenario_spec["degradation_strength"]),
                "--error-rate",
                str(scenario_spec["error_rate"]),
                "--seed",
                str(sample_seed),
            ]
            left = Path(str(prefix) + "_1.fq")
            right = Path(str(prefix) + "_2.fq")
            if args.force or not (left.exists() and right.exists()):
                run(cmd)
            sample_rows.append(
                {
                    "sample_id": sample_id,
                    "condition": condition,
                    "replicate": replicate,
                    "left": left,
                    "right": right,
                    "expression_tsv": expression_path,
                    "fragments": fragments,
                    "positional_bias": scenario_spec["positional_bias"],
                    "degradation_strength": scenario_spec["degradation_strength"],
                    "error_rate": scenario_spec["error_rate"],
                    "seed": sample_seed,
                }
            )
            all_weights[sample_id] = weights
    return sample_rows, all_weights


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header = ""
    sequence: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append(record_from_parts(header, "".join(sequence)))
                header = line[1:]
                sequence = []
            else:
                sequence.append(line.upper())
    if header:
        records.append(record_from_parts(header, "".join(sequence)))
    return records


def record_from_parts(header: str, sequence: str) -> FastaRecord:
    name = header.split()[0]
    metadata = {}
    for token in header.split()[1:]:
        if "=" in token:
            key, value = token.split("=", 1)
            metadata[key] = value
    gene = metadata.get("gene_id") or metadata.get("gene") or name.split("_i", 1)[0]
    return FastaRecord(name=name, header=header, sequence=sequence, gene=gene)


def gene_map_from_records(records: list[FastaRecord]) -> dict[str, str]:
    return {record.name: record.gene for record in records}


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.sequence), 80):
                handle.write(record.sequence[offset : offset + 80] + "\n")


def write_gene_map(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        handle.write("transcript_id\tgene_id\n")
        for record in records:
            handle.write(f"{record.name}\t{record.gene}\n")


def make_ambiguity_records(records: list[FastaRecord], seed: int) -> list[FastaRecord]:
    by_gene: dict[str, list[FastaRecord]] = defaultdict(list)
    for record in records:
        by_gene[record.gene].append(record)
    genes = sorted(by_gene)
    pair_count = max(1, len(genes) // 10)
    rng = random.Random(seed * 97_409 + 17)
    shuffled = genes[:]
    rng.shuffle(shuffled)
    replacements: dict[str, str] = {}
    for pair_index in range(pair_count):
        donor = shuffled[2 * pair_index]
        target = shuffled[2 * pair_index + 1]
        donor_records = sorted(by_gene[donor], key=lambda item: item.name)
        target_records = sorted(by_gene[target], key=lambda item: item.name)
        for iso_index, target_record in enumerate(target_records):
            donor_record = donor_records[iso_index % len(donor_records)]
            replacements[target_record.name] = mutate_sequence(
                donor_record.sequence,
                random.Random(seed * 1_000_003 + pair_index * 101 + iso_index),
                rate=0.02,
            )
    return [
        FastaRecord(
            name=record.name,
            header=record.header,
            sequence=replacements.get(record.name, record.sequence),
            gene=record.gene,
        )
        for record in records
    ]


def mutate_sequence(sequence: str, rng: random.Random, rate: float) -> str:
    bases = "ACGT"
    chars = list(sequence)
    for index, base in enumerate(chars):
        if rng.random() < rate:
            chars[index] = bases[(bases.index(base) + 1 + rng.randrange(3)) % 4]
    return "".join(chars)


def assign_gene_categories(
    genes: list[str],
    rng: random.Random,
    gene_totals: dict[str, float] | None = None,
) -> dict[str, dict[str, object]]:
    n_gene_de = max(1, round(len(genes) * 0.15))
    n_switch = max(1, round(len(genes) * 0.10))
    n_both = max(1, round(len(genes) * 0.05))
    positive_count = n_gene_de + n_switch + n_both
    if gene_totals:
        ranked = sorted(genes, key=lambda gene: (-gene_totals[gene], gene))
        eligible_count = max(positive_count, math.ceil(len(genes) * 0.75))
        eligible = ranked[:eligible_count]
    else:
        eligible = genes[:]
    rng.shuffle(eligible)
    selected = eligible[:positive_count]
    shuffled = selected + [gene for gene in genes if gene not in set(selected)]
    categories: dict[str, dict[str, object]] = {}
    for index, gene in enumerate(shuffled):
        if index < n_gene_de:
            category = "gene_de"
        elif index < n_gene_de + n_switch:
            category = "isoform_switch"
        elif index < n_gene_de + n_switch + n_both:
            category = "both"
        else:
            category = "null"
        de_index = index if category in {"gene_de", "both"} else -1
        if de_index >= 0:
            fold = 2.0 if de_index % 2 == 0 else 4.0
            direction = 1 if (de_index // 2) % 2 == 0 else -1
            condition_b_multiplier = fold if direction > 0 else 1.0 / fold
        else:
            condition_b_multiplier = 1.0
        categories[gene] = {
            "category": category,
            "condition_b_multiplier": condition_b_multiplier,
        }
    return categories


def make_base_weights(
    records: list[FastaRecord],
    dynamic_range: float,
    rng: random.Random,
) -> dict[str, float]:
    by_gene: dict[str, list[FastaRecord]] = defaultdict(list)
    for record in records:
        by_gene[record.gene].append(record)
    genes = sorted(by_gene)
    ranks = list(range(len(genes)))
    rng.shuffle(ranks)
    weights: dict[str, float] = {}
    for gene_index, gene in enumerate(genes):
        exponent = ranks[gene_index] / max(1, len(genes) - 1)
        gene_total = dynamic_range ** (1.0 - exponent)
        isoforms = sorted(by_gene[gene], key=lambda item: item.name)
        proportions = base_isoform_proportions(len(isoforms), gene_index)
        for record, proportion in zip(isoforms, proportions):
            weights[record.name] = gene_total * proportion
    return weights


def base_isoform_proportions(count: int, offset: int) -> list[float]:
    raw = [0.65, 0.25, 0.10] if count == 3 else [0.60, 0.25, 0.10, 0.05]
    if count not in {3, 4}:
        raw = [0.7**index for index in range(count)]
        total = sum(raw)
        raw = [value / total for value in raw]
    shift = offset % count
    return raw[shift:] + raw[:shift]


def perturb_weights(
    records: list[FastaRecord],
    categories: dict[str, dict[str, object]],
    base_weights: dict[str, float],
    condition: str,
    rng: random.Random,
) -> dict[str, float]:
    by_gene: dict[str, list[FastaRecord]] = defaultdict(list)
    for record in records:
        by_gene[record.gene].append(record)
    weights: dict[str, float] = {}
    for gene, isoforms_unsorted in by_gene.items():
        isoforms = sorted(isoforms_unsorted, key=lambda item: item.name)
        base = [base_weights[record.name] for record in isoforms]
        gene_total = sum(base)
        proportions = [value / gene_total for value in base]
        category = str(categories[gene]["category"])
        if condition == "B" and category in {"isoform_switch", "both"}:
            high = max(range(len(proportions)), key=proportions.__getitem__)
            low = min(range(len(proportions)), key=proportions.__getitem__)
            proportions[high], proportions[low] = proportions[low], proportions[high]
        multiplier = (
            float(categories[gene]["condition_b_multiplier"])
            if condition == "B"
            else 1.0
        )
        noisy_total = gene_total * multiplier * math.exp(rng.gauss(0.0, 0.08))
        noisy = [
            proportion * math.exp(rng.gauss(0.0, 0.03)) for proportion in proportions
        ]
        noisy_sum = sum(noisy)
        for record, value in zip(isoforms, noisy):
            weights[record.name] = noisy_total * value / noisy_sum
    return weights


def write_expression(path: Path, weights: dict[str, float]) -> None:
    with path.open("w") as handle:
        handle.write("transcript_id\texpression_weight\n")
        for transcript in sorted(weights):
            handle.write(f"{transcript}\t{weights[transcript]:.12g}\n")


def write_truth_effects(
    gene_path: Path,
    isoform_path: Path,
    records: list[FastaRecord],
    categories: dict[str, dict[str, object]],
    sample_rows: list[dict[str, object]],
    sample_weights: dict[str, dict[str, float]],
) -> None:
    by_gene: dict[str, list[str]] = defaultdict(list)
    for record in records:
        by_gene[record.gene].append(record.name)
    samples_by_condition: dict[str, list[str]] = defaultdict(list)
    for row in sample_rows:
        samples_by_condition[str(row["condition"])].append(str(row["sample_id"]))

    gene_rows: list[dict[str, object]] = []
    isoform_rows: list[dict[str, object]] = []
    for gene in sorted(by_gene):
        transcripts = sorted(by_gene[gene])
        condition_gene_means: dict[str, float] = {}
        condition_tx_means: dict[str, dict[str, float]] = {}
        for condition, sample_ids in samples_by_condition.items():
            totals = [
                sum(sample_weights[sample][tx] for tx in transcripts)
                for sample in sample_ids
            ]
            condition_gene_means[condition] = sum(totals) / len(totals)
            tx_means = {
                tx: sum(sample_weights[sample][tx] for sample in sample_ids)
                / len(sample_ids)
                for tx in transcripts
            }
            condition_tx_means[condition] = tx_means
        lfc = math.log2(condition_gene_means["B"] / condition_gene_means["A"])
        category = str(categories[gene]["category"])
        gene_rows.append(
            {
                "truth_gene": gene,
                "category": category,
                "is_gene_de": int(category in {"gene_de", "both"}),
                "is_isoform_switch": int(category in {"isoform_switch", "both"}),
                "truth_log2_fold_change": f"{lfc:.12g}",
                "condition_a_mean_weight": f"{condition_gene_means['A']:.12g}",
                "condition_b_mean_weight": f"{condition_gene_means['B']:.12g}",
            }
        )
        for condition in ("A", "B"):
            total = sum(condition_tx_means[condition].values())
            for tx in transcripts:
                isoform_rows.append(
                    {
                        "truth_gene": gene,
                        "truth_transcript": tx,
                        "condition": condition,
                        "mean_weight": f"{condition_tx_means[condition][tx]:.12g}",
                        "mean_proportion": f"{condition_tx_means[condition][tx] / total:.12g}",
                        "is_isoform_switch": int(
                            category in {"isoform_switch", "both"}
                        ),
                    }
                )
    write_tsv(gene_path, gene_rows)
    write_tsv(isoform_path, isoform_rows)


def concatenate(inputs: list[Path], output: Path) -> None:
    with output.open("wb") as target:
        for path in inputs:
            with path.open("rb") as source:
                while chunk := source.read(1024 * 1024):
                    target.write(chunk)


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError(f"cannot write empty TSV: {path}")
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


if __name__ == "__main__":
    raise SystemExit(main())
