"""Stress-test automatic bias correction on complementary samples of one paired library.

This measures robustness to deliberate sampling distortion. Expression truth is unknown,
and the experiment does not assess real differential expression performance."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import random
import re
import subprocess
import tempfile
from contextlib import ExitStack
from pathlib import Path


END, GC = 1.1, 12
WEIGHTS = {"null": (0, 0), "sequence": (END, 0), "gc": (0, GC), "joint": (END, GC)}
MODES = {"auto": [], "no_bias": ["--no-bias"]}
THREADS = 4
CLASS = dict.fromkeys(b"AG", 1) | dict.fromkeys(b"CT", -1)
DNA = re.compile(rb"[ACGTRYSWKMBDHVN]+")
RULE = (
    "Replay Python Random(seed) per scenario, one u=random() per pair. A if u<p, B otherwise. "
    "p=1/(1+exp(-z)), z=w1*(s(R1)+s(R2))+w2*(g-0.5), weights [w1,w2]. For the first two "
    "bases as sequenced, s=+1 for RR/YY, -1 for RY/YR (R=AG, Y=CT), 0 if short or ambiguous. "
    "Insert GC proxy g=(G+C)/(A+C+G+T) over both reads, counting overlap twice, 0.5 if uncalled."
)


def end_score(seq):
    return CLASS.get(seq[0], 0) * CLASS.get(seq[1], 0) if len(seq) >= 2 else 0


def probability(a, b, w1, w2):
    z = w1 * (end_score(a) + end_score(b)) if w1 else 0
    if w2:
        bases = a + b
        gc = bases.count(b"G") + bases.count(b"C")
        called = gc + bases.count(b"A") + bases.count(b"T")
        if called:
            z += w2 * (gc / called - 0.5)
    return 1 / (1 + math.exp(-z))


def open_input(path):
    with path.open("rb") as probe:
        return gzip.open(path, "rb") if probe.read(2) == b"\x1f\x8b" else path.open("rb")


def catalog(path):
    names, has_sequence = set(), False
    with open_input(path) as stream:
        for line in stream:
            if line.startswith(b">"):
                fields = line[1:].split()
                name = fields[0].decode() if fields else ""
                if not name or (names and not has_sequence) or name in names:
                    raise ValueError("empty or duplicate FASTA record")
                names.add(name)
                has_sequence = False
            elif line.strip():
                if not names or not DNA.fullmatch(line.strip().upper()):
                    raise ValueError("invalid FASTA sequence")
                has_sequence = True
    if not has_sequence:
        raise ValueError("empty FASTA or final record")
    return names


def reads(path, mate):
    tag = str(mate).encode()
    with open_input(path) as stream:
        for i, header in enumerate(stream, 1):
            seq, plus, qual = stream.readline(), stream.readline(), stream.readline()
            bases, scores = seq.rstrip(b"\r\n").upper(), qual.rstrip(b"\r\n")
            fields = header[1:].split()
            repeated = plus[1:].split(None, 1)
            if (not header.startswith(b"@") or not fields or header[1:2].isspace()
                    or not plus.startswith(b"+") or (repeated and repeated[0] != fields[0])
                    or not DNA.fullmatch(bases)
                    or len(bases) != len(scores) or not re.fullmatch(rb"[!-~]+", scores)):
                raise ValueError(f"invalid FASTQ mate {mate} record {i}")
            name = fields[0]
            if name.endswith((b"/1", b"/2")):
                if not name.endswith(tag) or len(name) == 2:
                    raise ValueError(f"invalid mate suffix at record {i}")
                name = name[:-2]
            if (len(fields) > 1 and fields[1].startswith((b"1:", b"2:"))
                    and not fields[1].startswith(tag)):
                raise ValueError(f"wrong mate at record {i}")
            yield name, bases, header + seq + plus + qual


def split(args, paths, weights):
    rng = random.Random(args.seed)
    digest = hashlib.sha256()
    counts, expected = dict.fromkeys(paths, 0), 0.0
    with ExitStack() as stack:
        files = {side: [stack.enter_context(p.open("wb")) for p in pair]
                 for side, pair in paths.items()}
        pairs = zip(reads(args.left, 1), reads(args.right, 2), strict=True)
        for i, ((x, a, left), (y, b, right)) in enumerate(pairs, 1):
            if x != y:
                raise ValueError(f"mismatched FASTQ IDs at pair {i}")
            digest.update(left)
            digest.update(right)
            p = probability(a, b, *weights)
            expected += p
            side = "A" if rng.random() < p else "B"
            counts[side] += 1
            files[side][0].write(left)
            files[side][1].write(right)
    if not all(counts.values()):
        raise ValueError("empty library or subset")
    return counts, expected / sum(counts.values()), digest.hexdigest()


def profile(path, names, pairs):
    tpm, counts = {}, []
    with path.open(newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        fields = rows.fieldnames or []
        if (not {"Name", "NumReads", "TPM"} <= set(fields) or "Replicate" in fields
                or len(fields) != len(set(fields)) or "" in fields):
            raise ValueError("invalid quant columns")
        for row in rows:
            name = row.pop("Name")
            if name not in names or name in tpm or None in row or not all(row.values()):
                raise ValueError(f"invalid transcript row {rows.line_num}")
            values = {k: float(v) for k, v in row.items()}
            if not all(math.isfinite(v) and v >= 0 for v in values.values()):
                raise ValueError(f"invalid measurement at row {rows.line_num}")
            tpm[name] = values["TPM"]
            counts.append(values["NumReads"])
    if len(tpm) != len(names):
        raise ValueError("incomplete transcript catalog")
    total, assigned = math.fsum(tpm.values()), math.fsum(counts)
    tolerance = max(0.001, len(names) * 0.0000005)  # allow per-row decimal rounding
    if (abs(total - 1e6) > tolerance or not 0 < round(assigned) <= pairs
            or abs(assigned - round(assigned)) > tolerance):
        raise ValueError(f"invalid totals for {pairs} pairs: TPM={total}, NumReads={assigned}")
    return tpm, {"transcripts": len(tpm), "tpm_sum": total, "assigned": assigned}


def redact(text, command=()):
    for arg in command:
        if isinstance(arg, Path):
            text = text.replace(str(arg), "<path>")
    return re.sub(r"(?<!\w)[/\\]\S*", "<path>", text.strip())


def compare(args, paths, counts, names, flags):
    result, tables = {}, {}
    for side, (left, right) in paths.items():
        out = left.with_suffix(".tsv")
        cmd = [args.mintx.absolute(), "quant", "--transcripts", args.transcripts.absolute(),
               "-1", left, "-2", right, "-o", out, "-t", str(THREADS), *flags]
        run = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE,
                             text=True, errors="replace")
        log = redact(run.stderr, cmd)
        if run.returncode:
            raise RuntimeError(f"quant {side} exited {run.returncode}: {log}")
        tables[side], result[side] = profile(out, names, counts[side])
        result[side]["stderr"] = log
        out.unlink()
    a, b = tables["A"], tables["B"]
    x, y = result["A"]["tpm_sum"], result["B"]["tpm_sum"]
    result["tv"] = 0.5 * math.fsum(abs(a[k] / x - b[k] / y) for k in names)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("mintx", "transcripts", "left", "right", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--seed", type=int, default=211)
    args = parser.parse_args(argv)
    inputs = [args.mintx, args.transcripts, args.left, args.right]
    if not 0 <= args.seed < 2**64 or not all(p.is_file() for p in inputs):
        parser.error("expected an unsigned 64-bit seed and regular input files")
    if not os.access(args.mintx, os.X_OK) or args.left.samefile(args.right):
        parser.error("expected executable MinTx and distinct mate files")
    if not args.output.parent.is_dir() or (args.output.exists() and (
            not args.output.is_file() or any(args.output.samefile(p) for p in inputs))):
        parser.error("invalid output or conflict with an input")
    names = catalog(args.transcripts)
    report = {
        "scope": __doc__.strip(), "transcripts": len(names), "scenarios": {},
        "parameters": {
            "mintx": args.mintx.name, "catalog": args.transcripts.name,
            "left": args.left.name, "right": args.right.name, "seed": args.seed,
            "threads": THREADS, "modes": MODES, "selection": RULE, "weights": WEIGHTS,
            "tv": "Half L1 distance between A and B TPM normalized over the full catalog",
        },
    }
    for scenario, weights in WEIGHTS.items():
        with tempfile.TemporaryDirectory() as folder:
            paths = {s: [Path(folder) / f"{s}_{m}.fq" for m in (1, 2)] for s in "AB"}
            counts, mean_p, digest = split(args, paths, weights)
            if report.setdefault("interleaved_fastq_sha256", digest) != digest:
                raise ValueError("library changed between scenarios")
            report["pairs"] = sum(counts.values())
            case = {"pairs": counts, "mean_p_A": mean_p}
            for mode, flags in MODES.items():
                case[mode] = compare(args, paths, counts, names, flags)
            case["tv_auto_minus_no_bias"] = case["auto"]["tv"] - case["no_bias"]["tv"]
            report["scenarios"][scenario] = case
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, ValueError, RuntimeError, csv.Error) as exc:
        raise SystemExit(redact(str(exc))) from None
