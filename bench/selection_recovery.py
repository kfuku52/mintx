#!/usr/bin/env python3
"""Audit one selected FASTA against its full MinTx parent and full RNA PAF.

FASTA IDs must be unique and selected sequences must match the parent exactly.
A zero-byte selection is valid. The component confidence TSV (transcript, length,
segments, fragment_bridges, mean_depth) must cover the entire parent exactly
once with matching lengths and finite nonnegative depths. Supply a JSON array
of distinct eligible IDs or a Salmon table with unique Name and finite nonnegative
TPM (eligible at >=1). Both require at least one eligible target.
All inputs, including unselected PAF rows, are checked before writing. The
output must not alias any input.

Count maximum one-to-one matches (bi90) and matches95 (bi95). Both strands and
secondary hits count, regardless of MAPQ. Each hit needs >=95% identity, block
>=100 and >=90% (bi90) or >=95% (bi95) coverage of both sequences. At each
cutoff F1 percent is 200 * match count / (records + targets),
including unaligned records and targets. Independently rematch bi90 for short
queries (<500 nt), depth_lt5 (mean depth <5) and Salmon targets with 1 <= TPM <5.
These counts can overlap and are not additive. Both TPM fields are null without
Salmon. No thresholds or percentages are rounded.
"""

import argparse
import json
from decimal import Decimal, InvalidOperation
from pathlib import Path

if __package__:
    from .one_to_one_recovery import matching_size
    from .protein_redundancy import fasta_records, rows
    from .representative_audit import read_evidence, unsigned, valid_id
else:
    from one_to_one_recovery import matching_size
    from protein_redundancy import fasta_records, rows
    from representative_audit import read_evidence, unsigned, valid_id


SUPPORT = "transcript\tlength\tsegments\tfragment_bridges\tmean_depth"


def read_selection(full, selected):
    sequences = {}
    if selected.stat().st_size:
        for name, seq in fasta_records(selected):
            if name in sequences or not valid_id(name) or not seq:
                raise ValueError(f"{selected}: duplicate or invalid FASTA record {name!r}")
            sequences[name] = seq
    lengths = {}
    for name, seq in fasta_records(full):
        if name in lengths or not valid_id(name) or not seq:
            raise ValueError(f"{full}: duplicate or invalid FASTA record {name!r}")
        if name in sequences and sequences[name] != seq:
            raise ValueError(f"{selected}: sequence differs from parent for {name}")
        lengths[name] = len(seq)
    if missing := sequences.keys() - lengths.keys():
        raise ValueError(f"{selected}: {min(missing)} absent from parent")
    return lengths, set(sequences)


def abundance(field, path, name):
    """Compare the original decimal value even immediately below a cutoff."""
    try:
        value = Decimal(field)
    except InvalidOperation as exc:
        raise ValueError(f"{path}: invalid value for {name}: {field!r}") from exc
    if (not field.isascii() or field.strip() != field or "_" in field
            or not value.is_finite() or value < 0):
        raise ValueError(f"{path}: expected finite nonnegative value for {name}: {field!r}")
    return value


def read_low_depth(path, lengths):
    remaining, low = lengths.copy(), set()
    for name, length, segments, bridges, depth in rows(path, SUPPORT):
        try:
            length, _, _ = map(unsigned, (length, segments, bridges))
        except ValueError as exc:
            raise ValueError(f"{path}: invalid length or component counts for {name}") from exc
        if remaining.pop(name, None) != length:
            raise ValueError(f"{path}: duplicate, unknown or wrong length for {name}")
        if abundance(depth, path, name) < 5:
            low.add(name)
    if remaining:
        raise ValueError(f"{path}: missing support for {min(remaining)}")
    return low


def read_targets(eligible, salmon):
    if (eligible is None) == (salmon is None):
        raise ValueError("supply exactly one of --eligible or --salmon")
    if eligible is not None:
        ids = json.loads(eligible.read_text(encoding="utf-8"))
        if not (isinstance(ids, list) and ids and all(map(valid_id, ids))
                and len(set(ids)) == len(ids)):
            raise ValueError(f"{eligible}: expected a nonempty list of unique target IDs")
        return set(ids), None

    seen, targets, low = set(), set(), set()
    with salmon.open(encoding="utf-8") as stream:
        header = stream.readline().rstrip("\n").split("\t")
        if (not {"Name", "TPM"}.issubset(header) or len(set(header)) != len(header)
                or not all(map(valid_id, header))):
            raise ValueError(f"{salmon}: expected distinct columns including Name and TPM")
        name_col, tpm_col = header.index("Name"), header.index("TPM")
        for i, line in enumerate(stream, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"{salmon}:{i}: malformed Salmon row")
            name = fields[name_col]
            if not valid_id(name) or name in seen:
                raise ValueError(f"{salmon}:{i}: duplicate or invalid Name {name!r}")
            seen.add(name)
            tpm = abundance(fields[tpm_col], salmon, name)
            if tpm >= 1:
                targets.add(name)
                if tpm < 5:
                    low.add(name)
    if not targets:
        raise ValueError(f"{salmon}: no targets with TPM >= 1")
    return targets, low


def audit(full, selected, support, paf, eligible=None, salmon=None):
    lengths, ids = read_selection(full, selected)
    low_depth = read_low_depth(support, lengths)
    targets, low = read_targets(eligible, salmon)
    graphs = read_evidence(paf, lengths, targets)[-1]
    bi90 = {q: ts for q, ts in graphs[90].items() if q in ids}
    matches = matching_size(bi90)
    matches95 = matching_size({q: ts for q, ts in graphs[95].items() if q in ids})
    denominator = len(ids) + len(targets)
    return dict(
        records=len(ids), targets=len(targets), matches=matches, matches95=matches95,
        F1_90=200 * matches / denominator, F1_95=200 * matches95 / denominator,
        short=matching_size({q: ts for q, ts in bi90.items() if lengths[q] < 500}),
        depth_lt5=matching_size({q: ts for q, ts in bi90.items() if q in low_depth}),
        tpm1to5_targets=None if low is None else len(low),
        tpm1to5_matches=None if low is None else matching_size(
            {q: ts & low for q, ts in bi90.items()}),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("full", "selected", "support", "paf", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--eligible", type=Path)
    group.add_argument("--salmon", type=Path)
    args = parser.parse_args()
    try:
        inputs = args.full, args.selected, args.support, args.paf, args.eligible, args.salmon
        if args.output.exists() and any(args.output.samefile(p) for p in inputs if p is not None):
            raise ValueError("output must differ from input files")
        report = audit(*inputs)
        output = json.dumps(report, indent=2, sort_keys=True) + "\n"
        args.output.write_text(output, encoding="utf-8")
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
