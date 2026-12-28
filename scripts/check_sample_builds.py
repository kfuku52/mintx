"""Exercise sample resume across default and mintx-v3/short-study builds."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import tempfile


def fixture(root):
    # short_study.rs::reads(64), followed by a shared, assemblable transcript.
    with (root / "pairs.fq").open("w") as out:
        def pair(index, left, right):
            for mate, seq in enumerate((left, right), 1):
                out.write(f"@{index}/{mate}\n{seq}\n+\n{'I' * len(seq)}\n")

        for i in range(4096):
            tag = "TCTGCATAACAGTGGG" if i < 128 else ""
            read = tag + "".join("ACGT"[((i % 64) >> (2 * (j % 4))) & 3] for j in range(40))
            pair(i, read, read)
        seq = "".join(random.Random(8531).choices("ACGT", k=800))
        for start in range(601):
            insert = seq[start:start + 200]
            pair(4096 + start, insert[:120], insert[-120:].translate(str.maketrans("ACGT", "TGCA"))[::-1])
    manifest = dict(sample="tags", library="rna", library_type="bulk-rna", taxid=2759,
                    layout="PE", runs=[dict(id="paired", left="pairs.fq", interleaved=True)])
    (root / "sample.json").write_text(json.dumps(manifest))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("default", type=Path)
    parser.add_argument("short_study", type=Path)
    args = parser.parse_args()
    builds = [args.default.resolve(), args.short_study.resolve()]
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        fixture(root)
        edges = []
        for feature, binary in enumerate(builds):
            name = f"out{feature}"
            command = ["sample", "--manifest", "sample.json", "--organism", "eukaryote",
                       "--genetic-code", "1", "--trim", "off", "-t", "1", "-o", name]
            subprocess.run([binary, *command], cwd=root, check=True)
            summary = root / name / "summary.json"
            saved = summary.read_bytes()
            data = json.loads(saved)
            if data["provenance"]["short_study"] is not bool(feature):
                raise ValueError(f"wrong build feature in {name}")
            edges.append(data["assembly"]["report"]["observed_edges"])
            subprocess.run([binary, *command, "--resume"], cwd=root, check=True)
            other = subprocess.run([builds[1 - feature], *command, "--resume"],
                                   cwd=root, capture_output=True, text=True)
            if other.returncode != 1 or "stale sample" not in other.stderr or summary.read_bytes() != saved:
                raise ValueError(f"invalid cross-build resume of {name}: {other.stderr}")
        if edges[0] == edges[1]:
            raise ValueError("tag fixture did not distinguish the two assembly policies")
        print("Both matching resumes passed and both cross-build resumes failed as expected.",
              "Observed edges", *edges)


if __name__ == "__main__":
    main()
