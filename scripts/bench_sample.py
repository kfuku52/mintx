"""Offline, paired benchmark of two release binaries on identical local inputs."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
from statistics import median
import subprocess
import tempfile
from time import perf_counter


def fixture(root, reads):
    rng = random.Random(8531)
    targets = ["".join(rng.choices("ACGT", k=1200)) for _ in range(50)]
    runs = []
    for i in range(2):
        name = f"run{i}.fq"
        runs.append(dict(id=f"R{i}", left=name))
        with (root / name).open("w") as out:
            for j in range(reads // 2):
                start = rng.randrange(1051)
                seq = rng.choice(targets)[start:start + 150]
                q = "I" * 150
                if j % 10 == 0:
                    seq = seq[:-13] + "AGATCGGAAGAGC"
                elif j % 13 == 0:
                    seq = seq[:-11] + "G" * 11
                elif j % 19 == 0:
                    q = q[:-9] + "!" * 9
                out.write(f"@{j}\n{seq}\n+\n{q}\n")
    manifest = dict(sample="bench", library="L1", library_type="bulk-rna",
                    layout="SE", taxid=2759, runs=runs[::-1])
    (root / "manifest.json").write_text(json.dumps(manifest))


def paired_fixture(root, reads, source):
    rng = random.Random(8531)
    targets = ["".join(rng.choices("ACGT", k=1200)) for _ in range(50)]
    complement = str.maketrans("ACGT", "TGCA")
    runs = [dict(id="pairs", left="pairs.fq", interleaved=True)]
    with (root / "pairs.fq").open("w") as out:
        for j in range(reads // 2):
            start = rng.randrange(851)
            insert = rng.choice(targets)[start:start + 350]
            left = insert[:151]
            right = insert[-151:].translate(complement)[::-1]
            if j % 101 == 0:
                right = right[:14] + "AGATCGGAAGAGC"
            elif j % 13 == 0:
                left = left[:-10] + "G" * 10
            for mate, seq in enumerate((left, right), 1):
                q = "I" * len(seq)
                if mate == 1 and j % 19 == 0:
                    q = q[:-9] + "!" * 9
                out.write(f"@{j}/{mate}\n{seq}\n+\n{q}\n")
    env = None
    if source in ("sra", "sralite"):
        # The existing test ABI emits 400,000 rows in "many" mode. It
        # exercises the spot reader but has no real archive decompression.
        library = root / "test-vdb"
        fixture_c = Path(__file__).resolve().parents[1] / "tests/fixtures/vdb.c"
        subprocess.run(["cc", "-shared", "-fPIC", fixture_c, "-o", library], check=True)
        env = dict(os.environ, MINTX_VDB_LIBRARY=str(library))
        seq = targets[0]
        bases = seq[:124] + "NN" + seq[226:350].translate(complement)[::-1]
        (root / "bases").write_text(bases)
        archive = "mixed." + source
        (root / archive).write_text("many")
        runs.append(dict(id="archive", left=archive))
    manifest = dict(sample="bench", library="L1", library_type="bulk-rna",
                    layout="PE", taxid=2759, runs=runs)
    (root / "manifest.json").write_text(json.dumps(manifest))
    return env


def run(binary, root, name, *, threads=1, extra=(), env=None, taxdump=None):
    policy = (["--taxdump", taxdump] if taxdump else
              ["--organism", "eukaryote", "--genetic-code", "1"])
    start = perf_counter()
    subprocess.run([binary, "sample", "--manifest", "manifest.json", *policy,
                    "-t", str(threads), "-o", name,
                    *extra], cwd=root, env=env, check=True)
    wall = perf_counter() - start
    out = root / name
    data = json.loads((out / "summary.json").read_text())
    elapsed = [data["stages"][k]["elapsed_us"] / 1e6 for k in ("assembly", "quant")]
    result = {}
    for path in sorted(out.glob("*/*")):
        if path.name == "stage.json":
            continue
        raw = path.read_bytes()
        if path.name == "report.tsv.gz":
            raw = gzip.decompress(raw)
        if path.name in ("report.tsv", "report.tsv.gz"):
            raw = b"".join(row for row in raw.splitlines(True)
                           if not row.split(b"\t")[0].endswith(b"_ms"))
        result[str(path.relative_to(out))] = hashlib.sha256(raw).hexdigest()
    for key in ("schema", "products", "quantification", "markers", "provenance"):
        result[key] = data[key]
    assembly = data["assembly"]
    del assembly["startup_us"]
    assembly["report"] = {k: v for k, v in assembly["report"].items()
                          if not k.endswith("_ms")}
    result["assembly"] = assembly
    result["validation"] = {k: v for k, v in data["validation"].items()
                            if k != "checkpoints_sha256"}
    return [wall] + elapsed, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--reads", type=int, default=60000)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--source", choices=("se", "pe", "sra", "sralite"), default="se",
                        help="FASTQ layout or PE plus simulated VDB rows")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--gzip", action="store_true")
    parser.add_argument("--trim", choices=("auto", "off", "on"))
    args = parser.parse_args()
    if args.reads % 2 or args.reads < 2 or args.repeats < 2:
        parser.error("use a positive even read count and at least two repeats")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        env = None
        if args.source == "se":
            fixture(root, args.reads)
        else:
            env = paired_fixture(root, args.reads, args.source)
        extra = ["--gzip"] if args.gzip else []
        if args.trim:
            extra.extend(["--trim", args.trim])
        binaries = [p.resolve() for p in (args.baseline, args.candidate)]
        expected = None
        timings = [[], []]
        for i in range(args.repeats + 1):
            for j in ([0, 1] if i % 2 == 0 else [1, 0]):
                elapsed, outputs = run(binaries[j], root, f"out{i}_{j}",
                                       threads=args.threads, extra=extra, env=env)
                if expected is None:
                    expected = outputs
                if outputs != expected:
                    raise ValueError(f"different results in trial {i}, binary {j}")
                if i:
                    timings[j].append(elapsed)
        for label, values in zip(("baseline", "candidate"), timings):
            print(label, "wall,assembly,quant seconds")
            for row in values:
                print(",".join(f"{v:.6f}" for v in row))
            print("medians", *(round(median(col), 6) for col in zip(*values)))
        print("equivalent results, including warmup", 2 * (args.repeats + 1))


if __name__ == "__main__":
    main()
