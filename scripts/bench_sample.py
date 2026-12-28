"""Offline, paired benchmark of two release binaries on identical local inputs."""
import argparse
import hashlib
import json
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


def run(binary, root, name):
    start = perf_counter()
    subprocess.run([binary, "sample", "--manifest", "manifest.json", "--organism",
                    "eukaryote", "--genetic-code", "1", "-t", "1", "-o", name],
                   cwd=root, check=True)
    wall = perf_counter() - start
    out = root / name
    data = json.loads((out / "summary.json").read_text())
    elapsed = [data["stages"][k]["elapsed_us"] / 1e6 for k in ("assembly", "quant")]
    result = {}
    for path in sorted(out.glob("*/*")):
        if path.name == "stage.json":
            continue
        raw = path.read_bytes()
        if path.name == "report.tsv":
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
    args = parser.parse_args()
    if args.reads % 2 or args.reads < 2 or args.repeats < 2:
        parser.error("use a positive even read count and at least two repeats")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fixture(root, args.reads)
        binaries = [p.resolve() for p in (args.baseline, args.candidate)]
        expected = None
        timings = [[], []]
        for i in range(args.repeats + 1):
            for j in ([0, 1] if i % 2 == 0 else [1, 0]):
                elapsed, outputs = run(binaries[j], root, f"out{i}_{j}")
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
