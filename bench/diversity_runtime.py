"""Run isolated local MinTx invocations and validate products before scoring."""

from collections import Counter
from dataclasses import dataclass
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

if __package__:
    from .diversity_io import differences, digest, paired_fasta, read_fasta, require
    from .diversity_observations import motif, quality_counts
    from .diversity_profile import PHRED, PHRED_Q20, compare_metadata, load, supplied, validate
    from .diversity_reads import MATES
else:
    from diversity_io import differences, digest, paired_fasta, read_fasta, require
    from diversity_observations import motif, quality_counts
    from diversity_profile import PHRED, PHRED_Q20, compare_metadata, load, supplied, validate
    from diversity_reads import MATES


def check_extra(args):
    """Reserve paths, sample size, thread count and truth-bearing options."""
    flags = {"--trim-quality", "--keep-short-fragments", "--prune-shallow-fragments",
             "--extend-orfs", "--orf-branches", "--no-orf-branches"}
    values = {"-k", "--k", "-l", "--min-len", "--correction", "--organism", "--high-depth",
              "--genetic-code", "--orf-starts", "--fragment-storage", "--max-memory"}
    tokens = iter(args)
    for token in tokens:
        if token in flags:
            continue
        name, eq, value = token.partition("=")
        require(name in values, f"unsupported or reserved candidate option {token}")
        if not eq:
            value = next(tokens, "")
        require(re.fullmatch(r"[A-Za-z0-9.]+", value), f"invalid value for {name}")


def executable(path):
    path = Path(path).resolve(strict=True)
    require(path.is_file() and os.access(path, os.X_OK), f"not executable: {path}")
    return path


def measure(command, cwd):
    """Collect rusage for exactly this process. RUSAGE_CHILDREN is cumulative."""
    stderr = cwd / "stderr"
    env = os.environ.copy()
    env["TMPDIR"] = str(cwd)
    env.setdefault("PATH", os.defpath)
    with stderr.open("xb") as log:
        start = time.perf_counter()
        with subprocess.Popen(command, cwd=cwd, env=env, stdout=subprocess.DEVNULL,
                              stderr=log, stdin=subprocess.DEVNULL) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            proc.returncode = os.waitstatus_to_exitcode(status)
        elapsed = time.perf_counter() - start
    text = stderr.read_text()
    if proc.returncode:
        raise RuntimeError(f"{command} exited {proc.returncode}\n{text}")
    rss = usage.ru_maxrss
    require(rss > 0, "missing process peak RSS")
    return text, dict(elapsed_s=elapsed, user_s=usage.ru_utime, system_s=usage.ru_stime,
                      peak_rss_kib=math.ceil(rss/1024) if sys.platform == "darwin" else rss)


PHASE_FIELDS = """
    fragments bases capped oversized adapters placed raw_pi error_proxy biallelic
    replicated_snps prefix_eligible unflagged_min min_starts candidates eligible_sites
    eligible_links contradicted repaired vetoed records changed substitutions
""".split()


def phase_line(log):
    lines = [s for s in log.splitlines() if s.startswith("mintx phase: ")]
    require(len(lines) == 1, "missing or repeated mintx phase line")
    fields = {}
    for part in lines[0].removeprefix("mintx phase: ").split():
        key, value = part.split("=", 1)
        require(key not in fields, f"duplicate phase field {key}")
        if key in ("raw_pi", "error_proxy"):
            fields[key] = None if value == "unknown" else float(value)
        elif key == "capped":
            require(value in ("false", "true"), "bad phase cap")
            fields[key] = value == "true"
        else:
            require(value.isdigit(), f"invalid phase count {key}")
            fields[key] = int(value)
    require(set(PHASE_FIELDS) <= fields.keys(), "missing phase counters")
    return {k: fields[k] for k in PHASE_FIELDS}


def check_phase(stats, primary, alternate, known, report):
    edits = [differences(seq, alternate[name]) for name, seq in primary.items()]
    require(stats["changed"] == sum(n > 0 for n in edits) and stats["substitutions"] == sum(edits)
            and stats["records"] == len(primary), "phase output counts disagree")
    require(stats["fragments"] == stats["prefix_eligible"] == known["fragments"]
            and stats["bases"] == known["read_bases"] and stats["adapters"] == known["motif_hits"]
            and not stats["capped"] and not stats["oversized"], "phase input counts disagree")
    require(stats["placed"] <= stats["fragments"] and stats["min_starts"] in (2, 3)
            and stats["eligible_sites"] <= stats["candidates"], "invalid phase support")
    if report is not None:
        metrics = report["metrics"]
        replication = metrics["biallelic_multiple_template_fraction"]
        require(stats["replicated_snps"] == replication["numerator"]
                and stats["biallelic"] == replication["denominator"], "phase SNP counts disagree")
        pi = metrics["expressed_pi"]
        if pi["denominator"] < 512:
            require(stats["raw_pi"] is None, "unsupported phase pi")
        else:
            require(math.isclose(stats["raw_pi"], pi["value"], abs_tol=5.001e-7),
                    "phase pi disagrees")
        phred = PHRED_Q20 if PHRED_Q20 in metrics else PHRED
        errors = [metrics[name]["value"] for name, minimum in
                  ((phred, 10000), ("mate_error_proxy", 1000),
                   ("singleton_disagreement", 1000)) if metrics[name]["denominator"] >= minimum]
        proxy = stats["error_proxy"]
        if errors:
            require(proxy is not None and math.isclose(proxy, max(errors), abs_tol=5.001e-7),
                    "phase error evidence disagrees")
        else:
            require(proxy is None, "unsupported phase error evidence")
        floor = max(0, known["fragments"] - known["extra_identical_pairs"] - known["motif_hits"])
        require(stats["unflagged_min"] == floor, "phase replication floor disagrees")


def prefix(root, limit):
    """Recount a short prefix directly from FASTQ for the cap-only replay."""
    pairs = set()
    bases = hits = 0
    qualities = Counter()
    with (root / MATES[0]).open() as a, (root / MATES[1]).open() as b:
        for i in range(limit):
            seqs = []
            for j, f in enumerate((a, b), 1):
                require(f.readline().strip() == f"@r{i}/{j}", "incorrect FASTQ order")
                seqs.append(f.readline().strip())
                require(f.readline().strip() == "+", "invalid separator")
                scores = f.readline().strip()
                require(len(seqs[-1]) == len(scores) > 0, "FASTQ quality mismatch")
                bases += len(scores)
                qualities[scores] += 1
            pairs.add(tuple(seqs))
            hits += any(map(motif, seqs))
    return dict(fragments=limit, read_bases=bases, motif_hits=hits,
                extra_identical_pairs=limit-len(pairs), **quality_counts(qualities, bases))


@dataclass
class Product:
    primary: dict
    alternate: dict | None
    report: dict | None
    phase: dict | None
    run: dict


def invoke(root, binary, extra, mode, case, known, hashes):
    profile = mode in ("combined", "declared", "limited", "profile_only")
    phased = mode in ("combined", "declared", "limited", "phase_only")
    metadata = supplied(case, mode == "declared")
    command = [str(binary), "assemble", "-1", "../r1.fq", "-2", "../r2.fq", "-t", "1",
               "-o", "main.fa", "--no-default-outputs", *extra]
    if profile:
        command.extend(["--profile-out", "raw.json"])
    if phased:
        command.extend(["--phased-out", "alt.fa"])
    if mode == "limited":
        command.extend(["--profile-max-fragments", "512"])
    if mode == "declared":
        for field in ("individuals", "ploidy", "strand"):
            command.extend(["--profile-" + field, str(metadata[field])])
    with TemporaryDirectory(dir=root) as work:
        work = Path(work)
        log, costs = measure(command, work)
        require(tuple(digest(root / p) for p in MATES) == hashes, "input changed during replay")
        primary = read_fasta(work / "main.fa")
        counts = re.findall(r"^mintx v3: k=\d+\s+(\d+) transcripts \((\d+) bases\)", log, re.M)
        if counts or mode != "baseline":
            require(counts == [(str(len(primary)), str(sum(map(len, primary.values()))))],
                    "primary catalog counts disagree")
        if mode != "baseline":
            require(all(name == f"tx{i}" for i, name in enumerate(primary, 1)),
                    "unexpected primary ID sequence")
        report = load(work / "raw.json") if profile else None
        if mode == "limited":
            validate(report, prefix(root, 512), primary, metadata, limit=512)
        elif profile:
            validate(report, known, primary, metadata)
        alternate = stats = None
        if phased:
            alternate = paired_fasta(primary, read_fasta(work / "alt.fa"), product=True)
            stats = phase_line(log)
            check_phase(stats, primary, alternate, known, None if mode == "limited" else report)
        else:
            require("mintx phase: " not in log, "unrequested phase pass")
        run = dict(mode=mode, argv=command, r1_sha256=hashes[0], r2_sha256=hashes[1], **costs,
                   records=len(primary), output_bases=sum(map(len, primary.values())),
                   supplied=report["supplied"] if profile else None,
                   sampling=report["sampling"] if profile else None,
                   primary_sha256=digest(work / "main.fa"),
                   alternate_sha256=digest(work / "alt.fa") if phased else None,
                   profile_sha256=digest(work / "raw.json") if profile else None,
                   warnings=[line for line in log.splitlines() if "warning" in line.lower()])
        return Product(primary, alternate, report, stats, run)


def replay(root, options, case, known, hashes):
    """All modes use the very same immutable input paths, with fresh products."""
    def run(mode):
        baseline = mode == "baseline"
        return invoke(root, options.baseline if baseline else options.mintx,
                      [] if baseline else options.candidate_arg, mode, case, known, hashes)

    main = run("combined")
    products = {"combined": main}
    modes = ["plain", "profile_only", "phase_only", "limited"] if case.name == "diploid" else []
    if case.declare:
        modes.append("declared")
    for mode in modes:
        other = run(mode)
        require(other.run["primary_sha256"] == main.run["primary_sha256"],
                f"{mode} changed the primary")
        if other.alternate is not None:
            require(other.run["alternate_sha256"] == main.run["alternate_sha256"]
                    and other.phase == main.phase, f"{mode} changed the alternative")
        if mode == "profile_only":
            require(other.report == main.report, "phase changed the profile")
        if mode == "limited":
            require((PHRED_Q20 in other.report["metrics"]) == (PHRED_Q20 in main.report["metrics"]),
                    "limited profile changed Phred metric availability")
        if mode == "declared":
            compare_metadata(main.report, other.report)
        products[mode] = other
    if options.baseline is not None:
        products["baseline"] = run("baseline")
    return products
