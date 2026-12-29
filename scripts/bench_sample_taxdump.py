"""Compare startup and completed resume with a local full and compact taxdump."""
import argparse
import json
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter

from bench_sample import fixture, run


def cohort(root, count):
    fixture(root, 6000)
    path = root / "manifest.json"
    manifest = json.loads(path.read_text())
    manifest["taxid"] = count + 1
    path.write_text(json.dumps(manifest))
    (root / "ids").write_text(f"{count + 1}\n")
    full = root / "full"
    full.mkdir()
    (full / "merged.dmp").write_text(f"{count + 1}\t|\t{count}\t|\n")
    with (full / "nodes.dmp").open("w") as nodes, (full / "names.dmp").open("w") as names:
        for i in range(1, count + 1):
            parent = 1 if i in (1, 2759) else 2759
            rank = {1: "no rank", 2759: "domain"}.get(i, "species")
            nodes.write(f"{i}\t|\t{parent}\t|\t{rank}\t|\t\t|\t0\t|\t0\t|\t1\t|\t{int(parent == 2759)}"
                        "\t|\t0\t|\t0\t|\t0\t|\t0\t|\tsynthetic node\t|\n")
            names.write(f"{i}\t|\tSynthetic species {i}\t|\t\t|\tscientific name\t|\n")
            names.write(f"{i}\t|\tAlternative {i}\t|\t\t|\tsynonym\t|\n")
    start = perf_counter()
    prep = Path(__file__).resolve().with_name("prepare_sample_taxdump.py")
    subprocess.run([sys.executable, "-B", prep, "--taxdump", "full", "--taxids", "ids",
                    "-o", "compact"], cwd=root, check=True)
    print("one-time preparation seconds", round(perf_counter() - start, 6))
    log = json.loads((root / "compact/provenance.json").read_text())
    digests = {}
    for dump, key in [("full", "inputs"), ("compact", "outputs")]:
        records = {k: v for k, v in log[key].items() if k.endswith(".dmp")}
        print(dump, "bytes", sum(v["bytes"] for v in records.values()))
        digests[dump] = {k: v["sha256"] for k, v in records.items()}
    return digests


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--nodes", type=int, default=1000000)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if args.nodes <= 2759 or args.repeats < 2:
        parser.error("use more than 2759 nodes and at least two repeats")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        digests = cohort(root, args.nodes)
        variants = [(binary.resolve(), dump) for binary in (args.baseline, args.candidate)
                    for dump in digests]
        times = [[] for _ in variants]
        expected = None
        for i in range(args.repeats + 1):
            order = list(range(len(variants)))
            for j in order if i % 2 == 0 else reversed(order):
                binary, dump = variants[j]
                name = f"out{i}_{j}"
                (wall, *_), result = run(binary, root, name, taxdump=dump)
                summary = root / name / "summary.json"
                saved = summary.read_bytes()
                startup = json.loads(saved)["assembly"]["startup_us"] / 1e6
                (resume, *_), replay = run(binary, root, name, taxdump=dump, extra=["--resume"])
                if replay != result or summary.read_bytes() != saved:
                    raise ValueError("completed resume changed results")
                plan = result["provenance"]
                if plan.pop("taxdump") != dump or plan["taxonomy"].pop("snapshot_sha256") != digests[dump]:
                    raise ValueError("incorrect snapshot provenance")
                for file in digests[dump]:
                    plan["files"].pop(str(Path(dump) / file))
                if expected is None:
                    expected = result
                if result != expected:
                    raise ValueError(f"different results in trial {i}, variant {j}")
                if i:
                    times[j].append([wall, startup, resume])
        for j, values in enumerate(times):
            print("baseline" if j < 2 else "candidate", variants[j][1], "wall,startup,resume seconds")
            for row in values:
                print(",".join(f"{v:.6f}" for v in row))
            print("medians", *(round(median(col), 6) for col in zip(*values)))
        print("equivalent results, including warmup and resume", 8 * (args.repeats + 1))


if __name__ == "__main__":
    main()
