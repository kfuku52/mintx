#!/usr/bin/env python3
r"""Compare short-read quantifiers on fixed catalogs with known molecule truth.

    python3 bench/quant_accuracy.py --mintx newbinary --baseline frozenbinary \
        --spike-root prepared_spike_dir --output results.json --seed 42

Omit --spike-root for synthetic cases only. Each library is replayed unchanged
with four threads. By default compare the two binaries' unflagged estimates.
With --auto-bias, compare the unflagged aa9b096b baseline to --no-bias and
the new default to explicit --seq-bias --gc-bias. Quality alone is then
measured with --no-bias --quality-aware.

Failed byte checks, changed bootstrap point estimates or invalid bootstrap
sums give a nonzero exit. Accuracy, SD ratios and fold changes are descriptive,
with no FDR inference. Undefined correlations and compositions use JSON null.
For the spike library, TPM and assigned counts refer to ERCCs alone unless
explicitly labeled SIRV or total.
"""

import argparse
import csv
import json
import math
import random
import statistics as stats
import subprocess
import tempfile
import time
from collections import Counter
from pathlib import Path
from typing import NamedTuple


READ, INSERT = 75, 220
PAIRS = 32_000
GC_LEVELS = (0.30, 0.40, 0.50, 0.60, 0.70)
RUN_PROBS = (0.20, 0.40, 0.60, 0.80)
GC_OFFSET = 0.15
END_FACTOR, GC_SLOPE = 5, 6
MODES = {
    "default": [],
    "sequence": ["--seq-bias"],
    "gc": ["--gc-bias"],
    "quality": ["--quality-aware"],
    "enhanced": ["--gc-bias", "--seq-bias", "--quality-aware"],
}
AUTO_MODES = {
    **MODES,
    "uncorrected": ["--no-bias"],
    "both": ["--seq-bias", "--gc-bias"],
    "quality": ["--no-bias", "--quality-aware"],
}
WEAK_EXPONENT = 0.25
GROUP_SIZE, LOG_SD = 3, 0.20
PSEUDO_TPM, LFC_THRESHOLD = 1.0, 1.0
BOOT_COUNTS = {"minor": 500, "major": 1500}
BOOT_REPS = 256
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def catalog(rng):
    """Cross GC content with dinucleotide preferences independent of GC."""
    sequences, molecules = {}, {}
    for gc in GC_LEVELS:
        for stay in RUN_PROBS:
            for _ in range(3):
                name = f"tx{len(sequences):02}"
                # Shuffle GC-rich and GC-poor blocks so
                # even fragments of the same transcript vary in GC content.
                offsets = [-GC_OFFSET, GC_OFFSET] * rng.randint(4, 6)
                rng.shuffle(offsets)
                purine = rng.choice([True, False])
                bases = []
                for offset in offsets:
                    for _ in range(INSERT):
                        if rng.random() > stay:
                            purine = not purine
                        if rng.random() < gc + offset:
                            bases.append("G" if purine else "C")
                        else:
                            bases.append("A" if purine else "T")
                sequences[name] = "".join(bases)
                molecules[name] = 2 ** rng.uniform(-1.5, 1.5)
    return sequences, molecules


def end_factor(a, b):
    # Adjacent purines or adjacent pyrimidines at either sequenced 5' end.
    # This preference is invariant under reverse complementation.
    return END_FACTOR if (a in "AG") == (b in "AG") else 1


def sites(sequences):
    """Every possible start is an opportunity for each molecule."""
    starts = []
    weights = {key: [] for key in ("null", "sequence", "gc", "combined")}
    for name, seq in sequences.items():
        for i in range(len(seq) - INSERT + 1):
            frag = seq[i:i + INSERT]
            end = end_factor(*frag[:2]) * end_factor(*frag[-2:])
            fraction = (frag.count("G") + frag.count("C")) / INSERT
            gc = 2 ** (GC_SLOPE * (fraction - 0.5))
            starts.append((name, i))
            weights["null"].append(1)
            weights["sequence"].append(end)
            weights["gc"].append(gc)
            weights["combined"].append(end * gc)
    return starts, weights


def sample(rng, starts, bias, molecules, n):
    # Normalize globally. Normalizing within transcripts would erase the
    # capture bias in their relative abundances.
    mass = [molecules[name] * w for (name, _), w in zip(starts, bias, strict=True)]
    return rng.choices(starts, weights=mass, k=n)


def enrich_target(rng, sequences, draws, target):
    """Change only the conditional start distribution on one transcript."""
    starts, weights = sites({target: sequences[target]})
    count = sum(k == target for k, _ in draws)
    enriched = iter(rng.choices(starts, weights=weights["sequence"], k=count))
    return [next(enriched) if site[0] == target else site for site in draws]


def quality_case(rng):
    """One mismatch to each close target. Only the Phred scores resolve it."""
    a, b, reads = [], [], []
    for _ in range(8):
        block = "".join(rng.choices("ACGT", k=INSERT + 40))
        x, y = 52, 60
        alt = list(block)
        for i in (x, y):
            alt[i] = block[i].translate(COMPLEMENT)
        a.append(block)
        b.append("".join(alt))
        mosaic = block[:x] + alt[x] + block[x + 1:]
        for start in range(40):
            # Identical sequences from A and B in a 4:1 ratio at every start.
            for error in (x, x, x, x, y):
                quality = ["I"] * READ
                quality[error - start] = "&"  # Q5, other bases Q40
                reads.append((mosaic[start:start + INSERT], "".join(quality)))
    rng.shuffle(reads)
    return {"A": "".join(a), "B": "".join(b)}, {"A": 4, "B": 1}, reads


def write_fasta(folder, sequences):
    path = folder / "catalog.fa"
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in sequences.items()))
    return path


def write_pairs(folder, fragments):
    paths = folder / "R1.fq", folder / "R2.fq"
    with paths[0].open("w") as left, paths[1].open("w") as right:
        for i, (frag, quality) in enumerate(fragments):
            mate = frag[-READ:].translate(COMPLEMENT)[::-1]
            left.write(f"@r{i}/1\n{frag[:READ]}\n+\n{quality}\n")
            right.write(f"@r{i}/2\n{mate}\n+\n{'I' * READ}\n")
    return paths


def rows(path, required):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not required <= set(fields) or len(fields) != len(set(fields)) or "" in fields:
            raise ValueError(f"{path.name}: invalid columns {fields}")
        for row in reader:
            if None in row or any(not v or not v.strip() for v in row.values()):
                raise ValueError(f"{path.name}: malformed row {reader.line_num}")
            yield row


def number(value):
    x = float(value)
    if not math.isfinite(x) or x < 0:
        raise ValueError(f"invalid nonnegative measurement {value!r}")
    return x


class Estimate(NamedTuple):
    count: float
    tpm: float


def estimates(path, ids, replicates=0):
    fields = {"Name", "NumReads", "TPM"}
    if replicates:
        fields.add("Replicate")
    tables = [{} for _ in range(replicates or 1)]
    for row in rows(path, fields):
        if not replicates and "Replicate" in row:
            raise ValueError(f"{path.name}: expected point estimates")
        name = row.pop("Name")
        rep = int(row.pop("Replicate")) if replicates else 1
        if not 1 <= rep <= len(tables):
            raise ValueError(f"{path.name}: invalid replicate {rep}")
        table = tables[rep - 1]
        if name not in ids or name in table:
            raise ValueError(f"{path.name}: unexpected or duplicate {name} in {rep}")
        values = {key: number(value) for key, value in row.items()}
        table[name] = Estimate(values["NumReads"], values["TPM"])
    for rep, table in enumerate(tables, 1):
        if len(table) != len(ids):
            raise ValueError(f"{path.name}: incomplete catalog in {rep}")
    return tables


def ranks(values):
    """Midranks, including tied undetected controls."""
    order = sorted(range(len(values)), key=values.__getitem__)
    result = [0.0] * len(order)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and values[order[j]] == values[order[i]]:
            j += 1
        for index in order[i:j]:
            result[index] = (i + 1 + j) / 2
        i = j
    return result


def tpm(mass):
    total = math.fsum(mass.values())
    return {name: value / total * 1e6 for name, value in mass.items()}


def score(truth, table, spike=False, dominant=None):
    observed = {k: table[k].tpm for k in truth}
    if spike and any(observed.values()):
        observed = tpm(observed)  # condition on ERCCs in the combined fit
    expected = list(truth.values())
    actual = list(observed.values())
    rho = None  # undefined for a constant vector
    if len(set(actual)) > 1 and len(set(expected)) > 1:
        rho = stats.correlation(ranks(expected), ranks(actual))
    absolute = math.fsum(abs(truth[k] - observed[k]) for k in truth)
    assigned = math.fsum(table[k].count for k in truth)
    result = {
        "tpm": observed, "mae_tpm": absolute / len(truth),
        "total_variation": absolute / 2e6 if any(actual) else None,
        "spearman": rho, "targets": len(truth),
        "detected": sum(table[k].count > 0 for k in truth),
        "assigned": assigned,
    }
    if spike:
        result["assigned_sirv"] = math.fsum(v.count for k, v in table.items() if k not in truth)
        result["assigned_total"] = assigned + result["assigned_sirv"]
    if dominant is not None:
        # Keep the full library denominator so shifts to/from the dominant target count.
        result["off_target_mae_tpm"] = stats.fmean(
            abs(truth[k] - observed[k]) for k in truth if k != dominant
        )
    return result


def fold_changes(groups, truth):
    """Center log ratios by the median across targets (majority unchanged)."""
    def mean(group, name):
        return stats.fmean(rep[name] for rep in groups[group]) + PSEUDO_TPM

    raw = {k: math.log2(mean("B", k) / mean("A", k)) for k in truth}
    shift = stats.median(raw.values())
    fitted = {k: x - shift for k, x in raw.items()}
    errors = [fitted[k] - v for k, v in truth.items()]
    calls = {k: v for k, v in fitted.items() if abs(v) >= LFC_THRESHOLD}
    up = sum(truth[k] > 0 and v > 0 for k, v in calls.items())
    down = sum(truth[k] < 0 and v < 0 for k, v in calls.items())
    false = sum(truth[k] == 0 for k in calls)
    unchanged = sum(v == 0 for v in truth.values())
    return {
        "log2_fc": fitted, "median_shift": shift,
        "mae": stats.fmean(map(abs, errors)),
        "rmse": math.sqrt(stats.fmean(x * x for x in errors)),
        "up_recovered": up, "down_recovered": down,
        "directional_recall": (up + down) / (len(truth) - unchanged),
        "wrong_direction": len(calls) - up - down - false,
        "false_changes": false, "false_change_rate_unchanged": false / unchanged,
    }


def bootstrap_stats(tables):
    n = sum(BOOT_COUNTS.values())
    p = BOOT_COUNTS["minor"] / n
    expected = math.sqrt(n * p * (1 - p))
    counts = []
    count_error = tpm_error = 0.0
    for table in tables:
        counts.append(table["minor"].count)
        count_error = max(count_error, abs(sum(x.count for x in table.values()) - n))
        tpm_error = max(tpm_error, abs(sum(x.tpm for x in table.values()) - 1e6))
    sd = stats.stdev(counts)
    return {
        "replicates": len(tables), "input_counts": BOOT_COUNTS,
        "minor_counts": counts, "mean": stats.fmean(counts),
        "sample_sd": sd, "binomial_sd": expected, "sd_ratio": sd / expected,
        "sd_within_20_percent": abs(sd / expected - 1) <= 0.2,
        "max_count_sum_error": count_error, "max_tpm_sum_error": tpm_error,
        "sums_ok": count_error <= 0.001 and tpm_error <= 0.001,
    }


def bias_modes(auto_bias):
    return ("default", "uncorrected", "both") if auto_bias else ("default",)


def byte_checks(auto_bias):
    if auto_bias:
        return {
            "baseline_uncorrected_bytes_equal": ("baseline", "uncorrected"),
            "default_both_bytes_equal": ("default", "both"),
        }
    return {"default_bytes_equal": ("baseline", "default")}


def compare(args, fasta, reads, molecules, *, singles=(), spike_ids=None, bootstrap=False,
            dominant=None):
    """Run every mode on the same files, with fresh private output paths."""
    auto_bias = getattr(args, "auto_bias", False)
    truth = tpm(molecules)
    spike = spike_ids is not None
    ids = spike_ids if spike else truth.keys()
    with tempfile.TemporaryDirectory() as scratch:
        def run(binary, label, flags):
            out = Path(scratch) / f"{label}.tsv"
            command = [binary, "quant", "--transcripts", fasta, "-1", reads[0],
                       "-2", reads[1], "-o", out, "-t", "4", *flags]
            subprocess.run(command, check=True, timeout=args.deadline - time.monotonic())
            return out, estimates(out, ids)[0]

        modes = AUTO_MODES if auto_bias else MODES
        files, tables = {}, {}
        files["baseline"], _ = run(args.baseline, "baseline", [])
        result = {"truth_tpm": truth}
        for mode in (*bias_modes(auto_bias), *singles, "enhanced"):
            files[mode], tables[mode] = run(args.mintx, mode, modes[mode])
            result[mode] = score(truth, tables[mode], spike, dominant)
        for key, (a, b) in byte_checks(auto_bias).items():
            result[key] = files[a].read_bytes() == files[b].read_bytes()
        if bootstrap:
            replicates = Path(scratch) / "replicates.tsv"
            point, _ = run(args.mintx, "point", [
                "--bootstraps", str(BOOT_REPS), "--bootstrap-out", replicates,
                "--bootstrap-seed", str(args.seed),
            ])
            check = bootstrap_stats(estimates(replicates, ids, BOOT_REPS))
            check["seed"] = args.seed
            check["point_counts"] = {k: v.count for k, v in tables["default"].items()}
            check["point_bytes_equal"] = point.read_bytes() == files["default"].read_bytes()
            result["bootstrap"] = check
    return result


def spike_case(args):
    root = args.spike_root
    fasta = root / "reference/SIRV_ERCC.truth.fa"
    reads = [root / f"data/ERR1898120_{mate}.fastq.gz" for mate in (1, 2)]
    names = []
    for line in fasta.read_text().splitlines():
        if line.startswith(">"):
            tokens = line[1:].split()
            if not tokens:
                raise ValueError("empty spike FASTA identifier")
            names.append(tokens[0])
    ids, ercc = set(), {}
    fields = {"transcript", "gene", "concentration", "structural", "abundance", "spike_class"}
    for row in rows(fasta.with_suffix(".tsv"), fields):
        name = row["transcript"]
        if name in ids:
            raise ValueError(f"duplicate spike transcript {name}")
        ids.add(name)
        concentration = number(row["concentration"])
        role = row["spike_class"], row["structural"], row["abundance"]
        if role == ("ERCC", "0", "1") and concentration > 0:
            ercc[name] = concentration
        elif role != ("SIRV", "1", "0"):
            raise ValueError(f"invalid spike truth for {name}")
    if len(ercc) != 92 or len(ids) <= 92 or set(names) != ids or len(names) != len(ids):
        raise ValueError("expected matching combined catalog and truth with 92 ERCCs")
    return compare(args, fasta, reads, ercc, spike_ids=ids)


def synthetic(args, folder):
    auto_bias = getattr(args, "auto_bias", False)
    rng = random.Random(args.seed)
    sequences, molecules = catalog(rng)
    fasta = write_fasta(folder, sequences)
    starts, weights = sites(sequences)
    cases = {}

    def evaluate(label, kind, mass, draws, singles=(), dominant=None):
        reads = write_pairs(folder, (
            (sequences[k][i:i + INSERT], "I" * READ) for k, i in draws
        ))
        case = compare(args, fasta, reads, mass, singles=singles, dominant=dominant)
        case.update(bias=kind, pairs=len(draws), distinct_starts=len(set(draws)),
                    sampled_pairs=Counter(k for k, _ in draws))
        if dominant is not None:
            case["dominant_target"] = dominant
        cases[label] = case

    def library(label, kind, mass, n, singles=()):
        draws = sample(rng, starts, weights[kind], mass, n)
        evaluate(label, kind, mass, draws, singles)

    library("null", "null", molecules, PAIRS, ("sequence", "gc"))
    for kind in ("sequence", "gc"):
        library(kind, kind, molecules, PAIRS, (kind,))
    library("combined", "combined", molecules, PAIRS)

    if auto_bias:
        # A separate stream leaves every shared library unchanged. Attenuate
        # both log preferences, still normalizing over the entire catalog.
        extra = random.Random(f"auto-bias:{args.seed}")
        weak = [w ** WEAK_EXPONENT for w in weights["combined"]]
        draws = sample(extra, starts, weak, molecules, PAIRS)
        evaluate("weak_combined", "weak_combined", molecules, draws)
        cases["weak_combined"]["weight_exponent"] = WEAK_EXPONENT

        # Give one target half the molecules. Pair the local enrichment with
        # its exact null allocation, including every other target's positions.
        target = extra.choice(list(molecules))
        mass = molecules.copy()
        mass[target] = math.fsum(v for k, v in mass.items() if k != target)
        control = sample(extra, starts, weights["null"], mass, PAIRS)
        evaluate("dominant_null", "null", mass, control, ("sequence",), target)
        local = enrich_target(extra, sequences, control, target)
        evaluate("local_sequence", "local_sequence", mass, local, ("sequence",), target)

    # Sample independent libraries from group means with multiplicative
    # lognormal variation. The common noise distribution preserves mean ratios.
    changed = len(molecules) // 6
    effects = [2, -2] * changed + [0] * (len(molecules) - 2 * changed)
    rng.shuffle(effects)
    truth = dict(zip(molecules, effects, strict=True))
    groups = {"A": [], "B": []}
    for group, labels in groups.items():
        for i in range(GROUP_SIZE):
            label = f"{group}{i + 1}"
            labels.append(label)
            mass = {
                k: m * (2 ** truth[k] if group == "B" else 1) * rng.lognormvariate(0, LOG_SD)
                for k, m in molecules.items()
            }
            library(label, "combined", mass, rng.randint(PAIRS * 3 // 4, PAIRS))
    change = {
        "groups": groups, "truth_log2_fc": truth, "replicate_log_sd": LOG_SD,
        "up": effects.count(2), "down": effects.count(-2), "unchanged": effects.count(0),
        "threshold_abs_log2_fc": LFC_THRESHOLD, "pseudocount_tpm": PSEUDO_TPM,
        "normalization": "median-centered log2 ratio of group mean TPM (B/A)",
    }
    for mode in (*bias_modes(auto_bias), "enhanced"):
        samples = {g: [cases[label][mode]["tpm"] for label in labels]
                   for g, labels in groups.items()}
        change[mode] = fold_changes(samples, truth)

    close, ratio, fragments = quality_case(rng)
    cases["quality"] = compare(args, write_fasta(folder, close), write_pairs(folder, fragments),
                               ratio, singles=("quality",))
    cases["quality"].update(pairs=len(fragments), error_phred=5, match_phred=40)

    # Fixed allocation to two unrelated, equally long targets isolates
    # resampling variation from sampling noise in the original library.
    targets = {k: "".join(rng.choices("ACGT", k=3000)) for k in BOOT_COUNTS}
    fragments = [(targets[k][i:i + INSERT], "I" * READ)
                 for k, count in BOOT_COUNTS.items()
                 for i in rng.sample(range(len(targets[k]) - INSERT + 1), count)]
    rng.shuffle(fragments)
    cases["resampling"] = compare(args, write_fasta(folder, targets),
                                  write_pairs(folder, fragments), BOOT_COUNTS, bootstrap=True)
    return cases, change


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--mintx", required=True)
    parser.add_argument("--baseline", required=True)
    parser.add_argument("--auto-bias", action="store_true",
                        help="benchmark automatic bias correction against uncorrected aa9b096b")
    parser.add_argument("--spike-root", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)
    if not 0 <= args.seed < 2**64:
        parser.error("--seed must be an unsigned 64-bit integer")
    args.deadline = time.monotonic() + 300
    with tempfile.TemporaryDirectory() as folder:
        cases, change = synthetic(args, Path(folder))
    if args.spike_root is not None:
        cases["ERR1898120_ERCC"] = spike_case(args)
    checks = {key: all(case[key] for case in cases.values()) for key in byte_checks(args.auto_bias)}
    boot = cases["resampling"]["bootstrap"]
    report = {
        "parameters": {
            "seed": args.seed, "threads": 4, "modes": AUTO_MODES if args.auto_bias else MODES,
            "read_length": READ,
            "insert": INSERT, "gc_levels": GC_LEVELS, "block_gc_offset": GC_OFFSET,
            "same_base_class_probabilities": RUN_PROBS, "end_factor": END_FACTOR,
            "end_preference": "two purines or two pyrimidines at each 5' end",
            "gc_log2_slope": GC_SLOPE, "detection": "NumReads > 0",
        },
        **checks, "libraries": cases, "fold_changes": change,
    }
    args.output.write_text(json.dumps(report, allow_nan=False, sort_keys=True, indent=2) + "\n")
    return 0 if all(checks.values()) and boot["sums_ok"] and boot["point_bytes_equal"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
