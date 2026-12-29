"""Strict, local file contracts shared by the diversity tools."""

import csv
import gzip
import hashlib
import io
import json
from contextlib import ExitStack
from pathlib import Path


def require(valid, message):
    if not valid:
        raise ValueError(message)


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fresh(path):
    path = Path(path)
    path.mkdir(mode=0o700, parents=True, exist_ok=False)
    return path.resolve()


def text_input(path):
    path = Path(path)
    return (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8")


def read_fasta(path):
    records = {}
    lengths = {}
    name = None
    with text_input(path) as stream:
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                fields = line[1:].split()
                require(fields and fields[0] not in records, f"{path}: bad or duplicate ID {line}")
                name = fields[0]
                records[name] = []
                for field in fields[1:]:
                    if field.startswith("len="):
                        require(name not in lengths and field[4:].isdigit(),
                                f"{path}: invalid length for {name}")
                        lengths[name] = int(field[4:])
            elif line:
                require(name and not set(line.upper()) - set("ACGTN"), f"{path}: invalid FASTA")
                records[name].append(line.upper())
    require(all(records.values()), f"{path}: empty FASTA sequence")
    sequences = {name: "".join(parts) for name, parts in records.items()}
    for name, length in lengths.items():
        require(len(sequences[name]) == length, f"{path}: inconsistent length for {name}")
    return sequences


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse(seq):
    return seq.translate(COMPLEMENT)[::-1]


def differences(left, right):
    return sum(x != y for x, y in zip(left, right, strict=True))


def paired_fasta(primary, alternate, *, product=False):
    """Return changed sequences keyed by original ID. Never strip arbitrary extensions."""
    result = {}
    for name, seq in alternate.items():
        base = name.removesuffix(".phased")
        if product:
            require(name != base, f"missing .phased suffix on {name}")
        elif name in primary:
            require(base == name or base not in primary, f"ambiguous ID {name}")
            base = name
        require(base in primary and base not in result, f"unexpected or repeated ID {name}")
        original = primary[base]
        require(len(seq) == len(original), f"changed length of {name}")
        if seq != original:
            require(differences(original, seq) < differences(original, reverse(seq)),
                    f"reversed or ambiguous orientation for {name}")
        result[base] = seq
    require(primary.keys() == result.keys(), "missing alternate IDs")
    if product:
        require(list(result) == list(primary), "alternate order differs")
    return result


def fraction(n, d):
    return n / d if d else None


class Tables(ExitStack):
    """Open one set per fresh result and reject partial or drifting rows."""

    def __init__(self, directory):
        super().__init__()
        self.root = directory
        self.writers = {}
        self.counts = {}

    def add(self, table, row):
        if table not in self.writers:
            path = self.root / table
            raw = self.enter_context(path.open("xb"))
            if table.endswith(".gz"):
                raw = self.enter_context(gzip.GzipFile(fileobj=raw, mode="wb", mtime=0))
            stream = self.enter_context(io.TextIOWrapper(raw, encoding="utf-8", newline=""))
            writer = csv.DictWriter(stream, tuple(row), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            self.writers[table] = writer
            self.counts[table] = 0
        writer = self.writers[table]
        require(row.keys() == set(writer.fieldnames), f"incomplete {table} row")
        writer.writerow({key: json.dumps(v, separators=(",", ":"), allow_nan=False)
                         if isinstance(v, (list, tuple, dict)) else v
                         for key, v in row.items()})
        self.counts[table] += 1
