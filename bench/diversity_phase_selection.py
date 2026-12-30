"""Compare native phase selection with standard and offline winners on known RNA mixtures."""

import argparse
import csv
from pathlib import Path
from tempfile import TemporaryDirectory

if __package__:
    from . import diversity_panel as panel, diversity_reads as reads, diversity_runtime as runtime
    from .diversity_benchmark import seeds
    from .diversity_io import digest, paired_fasta, read_fasta, require, reverse
    from .diversity_representatives import choose, read_map
    from .diversity_score import Scorer, compatible, matching
    from .diversity_truth import population_site
else:
    import diversity_panel as panel, diversity_reads as reads, diversity_runtime as runtime
    from diversity_benchmark import seeds
    from diversity_io import digest, paired_fasta, read_fasta, require, reverse
    from diversity_representatives import choose, read_map
    from diversity_score import Scorer, compatible, matching
    from diversity_truth import population_site


def validate(primary, before, after):
    """Return old -> new, rejecting any group split, merge or change of rank class."""
    require(primary.keys() == before.keys() == after.keys(), "different catalog IDs")
    winners = {}
    for name, seq in primary.items():
        p, length, orf = before[name]
        q, size, coding = after[name]
        require((size, coding) == (length, orf) and size == len(seq), f"metadata for {name}")
        require(winners.setdefault(p, q) == q and before[q][0] == p, f"group for {name}")
        require(before[p][1:] == before[q][1:], f"length or ORF change for {p}")
    return winners


def score(scorer, records, placements):
    # Collapse haplotypes into source transcripts *before* matching. The
    # scorer's ordinary near_one_to_one can credit both copies of one source.
    ref = scorer.ref
    near, exact, seen = {}, {}, set()
    for name, seq in records.items():
        key = min(seq, reverse(seq))
        if key in seen:
            continue
        seen.add(key)
        hit = placements[name]
        full = ref.exact.get(seq, set())
        edges = full or compatible(ref, seq, [] if hit.chimera else hit.candidates)[0]
        near[name] = {i for i, _ in edges}
        exact[name] = {i for i, _ in full}
    totals = scorer.score(records, placements=placements).totals
    return dict(locus=len(matching(near)), exact_locus=len(matching(exact)),
                switches=totals["adjacent_switches"], pairs=totals["adjacent_pairs"])


def compare(binary, case, seed, root):
    loci = panel.population(case, seed, False)
    reads.write_reads(root, reads.generate(case, seed, loci))
    standard, phase = root / "standard", root / "phase"
    for folder, extra in [(standard, ["--phased-out", "alt.fa"]),
                          (phase, ["--representative-selection", "phase"])]:
        folder.mkdir()
        runtime.measure([binary, "assemble", "-1", "../r1.fq", "-2", "../r2.fq", "-t", "1",
                         "--no-default-outputs", "-o", "full.fa", "--representatives", "rep.fa",
                         "--representative-map", "map.tsv", *extra], folder)
    require(digest(standard / "full.fa") == digest(phase / "full.fa"), "primary FASTA changed")
    primary = read_fasta(standard / "full.fa")
    before = read_map(standard / "map.tsv")
    winners = validate(primary, before, read_map(phase / "map.tsv"))
    alternate = paired_fasta(primary, read_fasta(standard / "alt.fa"), product=True)
    offline = choose(primary, alternate, before)
    het = sum(population_site(t, i, case)[0] for t in loci for i in t.sites)
    row = dict(seed=seed, design=case.name, donors=case.donors, ploidy=case.ploidy,
               H=het/(case.donors*sum(t.length for t in loci)), outputs=len(winners),
               changed=sum(p != q for p, q in winners.items()))
    scorer = Scorer(loci, case.read_length)
    placements = scorer.layout(primary)
    for label, ids, folder in [("0", winners, standard), ("1", winners.values(), phase),
                               ("offline", offline.values(), None)]:
        records = {name: primary[name] for name in ids}
        if folder:
            require(records == read_fasta(folder / "rep.fa"), "FASTA disagrees with map")
        for key, value in score(scorer, records, placements).items():
            row[f"{key}_{label}"] = value
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mintx", type=runtime.executable, required=True)
    parser.add_argument("--seeds", type=seeds, required=True)
    parser.add_argument("--output", type=Path, required=True, help="new TSV file")
    args = parser.parse_args()
    with args.output.open("x", newline="", encoding="utf-8") as stream:
        writer = None
        for seed in args.seeds:
            for case in panel.FULL:
                if case.name == "twin_pool":  # same FASTQs as diploid
                    continue
                with TemporaryDirectory() as tmp:
                    row = compare(args.mintx, case, seed, Path(tmp))
                if writer is None:
                    writer = csv.DictWriter(stream, list(row), delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                writer.writerow(row)
                stream.flush()


if __name__ == "__main__":
    main()
