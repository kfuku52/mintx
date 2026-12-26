"""Regression checks for output accounting, including the recorded real remappings."""
from collections import Counter
import os
from pathlib import Path
import random
import shutil
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import v3_output_study as study
    from . import v3_output_study_classify as classifier
else:
    import v3_output_study as study
    import v3_output_study_classify as classifier


def hit(q, t, a=0, b=200, span=None, *, block=None, matches=None):
    span = b-a if span is None else span
    block = max(b-a, span) if block is None else block
    matches = (95*block + 99)//100 if matches is None else matches
    return (f"{q}\t200\t{a}\t{b}\t+\t{t}\t200\t0\t{span}\t{matches}\t{block}"
            "\t0\ttp:A:S\n")


class Classification(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.paf = Path(tmp.name) / "hits"
        self.tpm = {"x": 1, "y": 2, "z": 0, "l": 0.999}
        self.seqs = dict.fromkeys([*self.tpm, "absent"], "A"*200)
        self.genes = {t: t for t in self.seqs}

    def score(self, queries, lines, flags=None):
        self.paf.write_text("".join(lines))
        return study.classify(queries, self.paf, self.seqs, self.genes, self.tpm, flags)

    def test_driver_exposes_classifier_helpers(self):
        for name in ("queries", "canonical", "reference", "classify", "partition", "signals",
                     "split_evidence", "Classification", "differences", "BINS", "COMP"):
            self.assertIs(getattr(study, name), getattr(classifier, name))

    def test_partition_distinguishes_unmeasured_from_zero(self):
        result = self.score({"q": "A"*200}, [])
        fields = list(study.rows(study.EVIDENCE / "v3_output_study_partition.tsv")[0])
        for measured, expected in ((False, ""), (True, 0)):
            row = study.partition_row("run", "full", "legacy", result, has_genome=measured)
            self.assertEqual(row["flag_genome_split"], expected)
            self.assertEqual(row["flag_both_split"], expected)
            self.assertEqual(list(row), fields)
            self.assertEqual(row[fields[-1]], 0)

    def test_duplicate_copies_can_both_match(self):
        records = {"a": "A"*200, "b": "A"*200, "c": "T"*200}
        lines = [hit("a", "x"), hit("a", "y"), hit("b", "x"), hit("c", "y")]
        score, bins, *_ = self.score(records, lines)
        self.assertEqual((score["bilateral"], score["hit_ids"], score["hit_sequences"]), (3, 2, 1))
        self.assertEqual((score["matches"], bins["duplicate_bilateral"], bins["competition"]), (2, 1, 0))
        self.assertEqual(self.score(records, lines), self.score(study.variant(records, "order"), lines[::-1]))

    def test_competition_is_a_deficit_not_an_arbitrary_loser(self):
        records = {"a": "A"*200, "b": "C"*200, "c": "AC"*100, "p": "GT"*100, "u": "T"*200}
        lines = [hit("a", "x"), hit("b", "x"), hit("c", "x"), hit("c", "y"),
                 hit("a", "y", b=180, span=179), hit("p", "x", b=180, span=179)]
        score, bins, *_ = self.score(records, lines)
        self.assertEqual((score["matches"], score["partial"], score["residual"]), (2, 1, 2))
        self.assertEqual((bins["competition"], bins["duplicate_other"]), (1, 1))
        self.assertEqual(self.score(records, lines), self.score(records, lines[::-1]))

    def test_exact_boundaries_and_overlapping_signals(self):
        records = {q: "A"*i + "C"*(200-i) for i, q in enumerate("abcdefghijklmn")}
        lines = [
            hit("a", "x", b=180, span=180), hit("b", "x", b=190, span=190),
            hit("c", "l"), hit("d", "z"), hit("e", "absent"),
            hit("f", "x", b=179, span=180), hit("g", "x", b=179, span=179),
            hit("h", "x", matches=189), hit("i", "x", matches=99, block=99, b=99, span=99),
            hit("j", "x", b=180, span=179), hit("j", "l"), hit("k", "l"), hit("k", "z"),
            hit("l", "x", b=100, span=100, block=100, matches=95),
            hit("l", "y", a=100, span=100, block=100, matches=95),
            hit("m", "x", b=179, span=180), hit("m", "l")]
        score, bins, overlay, *_ = self.score(records, lines)
        self.assertEqual((score["matches"], score["matches95"], score["bilateral"]), (1, 1, 2))
        self.assertEqual((score["partial"], score["residual"]), (1, 12))
        self.assertEqual(+Counter(bins), dict(competition=1, low=1, zero=1, missing=1, extension=1,
                                             unresolved=1, weak=2, mixed=2, split=1, no_paf=1))
        self.assertEqual((overlay["below"], overlay["low"], overlay["covered_also_below"]), (5, 3, 1))
        self.assertEqual(self.score(records, lines), self.score(records, lines[::-1]))

    def test_split_needs_two_genes_and_separated_spans_or_independent_genome_flag(self):
        records = {"a": "C"*200}
        lines = [hit("a", "x", b=100, span=100), hit("a", "y", a=75, span=125)]
        self.assertEqual(self.score(records, lines)[1]["split"], 1)
        overlap = [lines[0], hit("a", "y", a=74, span=126)]
        self.assertEqual(self.score(records, overlap)[1]["unresolved"], 1)
        self.genes["y"] = "x"
        self.assertEqual(self.score(records, lines)[1]["unresolved"], 1)
        self.assertEqual(self.score(records, lines, {"a"})[1]["split"], 1)

    def test_mixed_exact_copies_do_not_depend_on_first_record(self):
        records = {"a": "C"*200, "b": "G"*200}
        lines = [hit("a", "z"), hit("b", "l")]
        self.assertEqual(+Counter(self.score(records, lines)[1]), dict(duplicate_other=1, mixed=1))
        self.assertEqual(self.score(records, lines), self.score(dict(reversed(records.items())), lines))

    def test_invalid_inputs_fail(self):
        for text in (">q\nA\n>q\nC\n", ">q\n", ">q\n*\n"):
            self.paf.write_text(text)
            with self.assertRaises(ValueError):
                study.queries(self.paf)
        for line in ("short\n", hit("a", "unknown"), hit("b", "x"),
                     hit("a", "x", b=201), hit("a", "x", span=201)):
            with self.assertRaises(ValueError):
                self.score({"a": "A"*200}, [line])

    def test_unlisted_duplicate_is_neither_zero_nor_eligible(self):
        ref = self.paf.with_name("cdna.fa")
        ref.write_text(">x gene:a\nCCAAA\n>u gene:b\nCCAAA\n")
        self.paf.write_text("Name\tLength\tTPM\nx\t2\t1\n")
        _, _, tpm, meta = study.reference(ref, self.paf)
        self.assertEqual(tpm, {"x": 1})
        self.assertEqual((meta["shorter"], meta["missing_with_copy"]), (1, 1))
        self.paf.write_text("Name\tLength\tTPM\nx\t2\tnan\n")
        with self.assertRaises(ValueError):
            study.reference(ref, self.paf)


class Permutations(unittest.TestCase):
    def test_live_minimap2_canonical_copies_with_more_ties_than_secondary_slots(self):
        mm = os.environ.get("MINTX_TEST_MINIMAP2") or shutil.which("minimap2")
        if not mm:
            self.skipTest("Set MINTX_TEST_MINIMAP2 to run the live tie fixture")
        rng = random.Random(20261226)
        seq = "".join(rng.choice("ACGT") for _ in range(600))
        original = {"a": seq, "b": seq, "c": seq.translate(study.COMP)[::-1], "d": "N"*300}
        limit = int(study.OPTIONS[study.OPTIONS.index("-N") + 1])
        targets = {f"t{i}": seq for i in range(limit + 7)}
        with tempfile.TemporaryDirectory() as tmp:
            ref, query, paf = (Path(tmp) / name for name in ("ref.fa", "query.fa", "hits.paf"))
            study.write_query(ref, targets)
            for change in ("original", "swap", "order"):
                names = study.canonical(study.variant(original, change))
                study.write_query(query, names)
                self.assertEqual(Counter(study.queries(query).values()), Counter(original.values()))
                with paf.open("wb") as out:
                    subprocess.run([mm, *study.OPTIONS, ref, query], stdout=out, check=True)
                observed = query.read_bytes(), paf.read_bytes()
                if change == "original":
                    expected = observed
                else:
                    self.assertEqual(observed, expected, change)
            # Compare within this mapper version. Which tied targets survive can vary.
            hits = Counter(h["query"] for h in study.ev.parse_paf(paf))
            self.assertEqual(set(hits), {q for q, s in names.items() if s != original["d"]})
            self.assertTrue(all(1 < n <= limit + 1 < len(targets) for n in hits.values()), hits)
            result = study.classify(names, paf, targets, {t: t for t in targets}, dict.fromkeys(targets, 1))
            self.assertEqual((result.score["matches"], result.bins["no_paf"]), (3, 1))

    def test_swap_is_not_reordering_or_renaming_to_fresh_ids(self):
        original = {"tx1962": "AC", "tx1963": "GT", "q": "AC", "r": "CC"}
        swap = study.variant(original, "swap")
        order = study.variant(original, "order")
        pair = study.variant(original, "pair")
        self.assertEqual(list(swap), list(reversed(original)))
        self.assertEqual(list(swap.values()), list(original.values()))
        self.assertNotEqual(original, swap)
        self.assertEqual(order, original)
        self.assertNotEqual(list(order), list(original))
        self.assertEqual(pair, {"tx1962": "GT", "tx1963": "AC", "q": "AC", "r": "CC"})
        expected = list(study.canonical(original).items())
        self.assertEqual(Counter(dict(expected).values()), Counter(original.values()))
        for records in (swap, order, pair, {"w": "CC", "x": "AC", "y": "GT", "z": "AC"}):
            self.assertEqual(list(study.canonical(records).items()), expected)
        self.assertNotEqual(study.canonical(original), study.canonical(dict(original, s="AC")))

    def test_changed_target_id_and_unchanged_sequence_are_distinct(self):
        def result(t):
            return study.Classification({}, {}, Counter(), Counter(), Counter({("AA", t): 1}), Counter())
        delta = study.differences(result("x"), result("y"), {"x": "AA", "y": "AA"})
        self.assertEqual((delta["ids_added"], delta["ids_lost"], delta["sequences_added"],
                          delta["sequences_lost"]), (1, 1, 0, 0))


class OutputPaths(unittest.TestCase):
    def test_refuse_unpinned_or_linked_sources_before_cargo(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            base = work / "base"
            base.mkdir()
            for name in ("Cargo.lock", "Cargo.toml"):
                (base / name).touch()
            for name in ("crates", "src", "tests"):
                (base / name).mkdir()
            with self.assertRaisesRegex(ValueError, "wrong 0.7.0 baseline"):
                study.build(work)
            (base / "src/link").symlink_to(base / "Cargo.lock")
            with self.assertRaisesRegex(ValueError, "unsafe source entry"):
                study.build(work)
            self.assertFalse((work / "target").exists())

    def test_panel_writes_fresh_tsv(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "panel.tsv"
            with patch("sys.argv", ["study", "panel", str(path)]):
                study.main()
            self.assertEqual(path.read_bytes(), (study.EVIDENCE / "v3_output_study_panel.tsv").read_bytes())

    def test_report_rejects_substituted_assembly_or_build_receipt(self):
        assembly = study.read(study.EVIDENCE / "v3_output_study.json")["assembly"]
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            study.save(work / "alignments.json", {})
            study.save(work / "build.json", dict(commit=study.PUBLIC_COMMIT, source=study.SOURCE,
                                                  binary=assembly["binary"]))
            for changes, error in [
                (dict(source="0"*64), "wrong assembly provenance"),
                (dict(binary="0"*64), "unrecognized historical build"),
                (dict(commit=study.PUBLIC_COMMIT, binary="0"*64), "changed build receipt"),
            ]:
                study.save(work / "assembly.json", {**assembly, **changes})
                with self.subTest(error=error), self.assertRaisesRegex(ValueError, error):
                    study.report(work, work, work)

    def test_reject_existing_panel_and_every_report_destination_before_writing(self):
        files = ["v3_output_study.json", "v3_output_study_panel.tsv",
                 "v3_output_study_scores.tsv", "v3_output_study_partition.tsv"]
        for name in ["panel.tsv", *files]:
            for kind in ("regular", "symlink", "dangling"):
                with self.subTest(name=name, kind=kind), tempfile.TemporaryDirectory() as tmp:
                    root = Path(tmp)
                    path = root / name
                    target = path if kind == "regular" else root / "target"
                    if kind != "dangling":
                        target.write_bytes(b"preserve")
                    if kind != "regular":
                        path.symlink_to(target)
                    before = set(root.iterdir())
                    args = ["report", tmp, tmp, tmp] if name in files else ["panel", str(path)]
                    with patch("sys.argv", ["study", *args]), self.assertRaises(FileExistsError):
                        study.main()
                    self.assertEqual(set(root.iterdir()), before)
                    if kind != "regular":
                        self.assertEqual(path.readlink(), target)
                    if kind != "dangling":
                        self.assertEqual(target.read_bytes(), b"preserve")


class Evidence(unittest.TestCase):
    def test_panel_rejects_lock_substitution_and_manifest_drift(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in study.read(study.EVIDENCE / "v3_output_study.json")["inputs"]:
                shutil.copyfile(study.EVIDENCE / name, root / name)
            self.assertEqual(study.panel(root), study.panel())
            phase = root / "phase1_completeness.json"
            original = study.read(phase)
            lock = root / "phase1_lock.json"
            for name in ("phase1_lock.json", "v3_fragment_recovery.json"):
                path = root / name
                content = path.read_bytes()
                path.write_bytes(content + b" ")
                with self.subTest(name=name), self.assertRaisesRegex(ValueError, "Phase 1 lock"):
                    study.panel(root)
                path.write_bytes(content)
            # A current or even jointly edited lock must never replace the measured pin.
            for suffix in (b"", b" "):
                lock.write_bytes(lock.read_bytes() + suffix)
                study.save(phase, dict(original, lock_sha256=study.sha(lock)))
                with self.subTest(suffix=suffix), self.assertRaisesRegex(ValueError, "Phase 1 lock"):
                    study.panel(root)

    def test_panel_rejoins_latest_default_per_species(self):
        actual = study.panel()
        self.assertEqual([{k: str(v) for k, v in row.items()} for row in actual],
                         study.rows(study.EVIDENCE / "v3_output_study_panel.tsv"))
        by_cell = {(r["run"], r["tool"]): r for r in actual}
        self.assertEqual(len(by_cell), 48)
        totals = Counter()
        differences = []
        for (run, tool), r in by_cell.items():
            self.assertEqual(r["residual"], r["records"] - r["matches"] - r["partial"])
            totals[tool] += r["residual"]
            if tool == "candidate":
                self.assertEqual(r["duplicates"], "0")
                differences.append(r["residual"] - by_cell[run, "translig"]["residual"])
        self.assertEqual(totals, {"candidate": 185697, "current": 185836, "mintx-v3": 190366,
                                  "translig": 101466, "rnaspades": 179492, "rnabloom": 162952})
        self.assertEqual(sorted(differences), [988, 4577, 7958, 10748, 13298, 13577, 15484, 17601])
        self.assertEqual(sum(differences), 84231)

    def test_recorded_and_public_hashes(self):
        root = study.EVIDENCE
        meta = study.read(root / "v3_output_study.json")
        replay = meta.pop("public_replay")
        # Pin the entire pre-integration manifest, including the split driver's hashes.
        self.assertEqual(study.digest(study.plan.encode(meta)),
                         "716d8a14ab9593b1753dcf1112f16e0c4bf25e3cd25d3ec96621b5713ffd7a41")
        self.assertEqual(replay["measured_commit"], study.MEASURED_COMMIT)
        self.assertEqual(replay["commit"], study.PUBLIC_COMMIT)
        self.assertEqual(replay["base_files_sha256"], study.BASE_FILES_SHA)
        self.assertEqual(meta["assembly"]["source"], study.SOURCE)
        self.assertEqual(meta["inputs"]["phase1_lock.json"], study.MEASURED_LOCK)
        self.assertEqual(set(meta["scripts"]), set(study.SCRIPTS))
        changes = replay["changes"]
        self.assertEqual(set(changes), {
            "docs/evidence/phase1_lock.json", "docs/evidence/v3_fragment_recovery.json",
            "bench/v3_output_study.py", "bench/evaluate_real_rnaseq_assemblies.py",
            "bench/phase1_plan.py", "bench/phase1_representatives.py",
        })
        for group, directory in (("scripts", "bench"), ("inputs", "docs/evidence")):
            for name, recorded in meta[group].items():
                path = f"{directory}/{name}"
                actual = study.sha(study.plan.ROOT / path)
                if path in changes:
                    self.assertNotEqual(actual, recorded, path)
                    self.assertEqual(changes[path], dict(recorded_sha256=recorded, public_sha256=actual), path)
                else:
                    self.assertEqual(actual, recorded, path)

    def test_integrity_and_partition(self):
        root = study.EVIDENCE
        meta = study.read(root / "v3_output_study.json")
        for name, record in meta["tables"].items():
            self.assertEqual((study.sha(root / name), len(study.rows(root / name))),
                             (record["sha256"], record["rows"]))
            self.assertFalse(any(line.endswith(b"\t") for line in (root / name).read_bytes().splitlines()), name)
        self.assertEqual(meta["direct_controls"], 8)
        self.assertEqual(sum(r["pairs"] for r in meta["assembly"]["libraries"].values()), 5143493)
        tie = meta["assembly"]["libraries"][study.FLY]["tie"]
        self.assertIn("FBtr0307760", tie["gained"])
        self.assertEqual((tie["original"], tie["swapped"], len(tie["lost"])), (21, 21, 4))
        scores = study.rows(root / "v3_output_study_scores.tsv")
        bins = study.rows(root / "v3_output_study_partition.tsv")
        self.assertEqual(len(bins), 16)
        full = [s for s in scores if (s["catalog"], s["method"], s["change"]) ==
                ("full", "legacy", "original")]
        self.assertEqual([sum(int(r[k]) for r in full) for k in
                          ("records", "matches", "matches95", "partial", "residual")],
                         [77183, 5984, 2698, 59050, 12149])
        for method in ("legacy", "stable"):
            subset = [r for r in bins if r["catalog"] == "full" and r["method"] == method]
            self.assertEqual([sum(int(r[k]) for r in subset) for k in study.BINS],
                             [0, 1523, 0, 22, 87, 0, 423, 276, 231, 4008, 612, 4967])
        for s in scores:
            self.assertEqual(int(s["records"]), sum(int(s[k]) for k in ("matches", "partial", "residual")))
            self.assertLessEqual(int(s["matches95"]), int(s["matches"]))
            if s["change"] != "original":
                continue
            r, = [row for row in bins if all(row[k] == s[k] for k in ("run", "catalog", "method"))]
            self.assertEqual(sum(int(r[k]) for k in study.BINS), int(s["residual"]))
            self.assertEqual(int(r["residual"]), int(s["residual"]))
            self.assertEqual(int(r["competition"])+int(r["duplicate_bilateral"]),
                             int(s["bilateral"])-int(s["matches"]))

    def test_real_permutations_and_fly_tie(self):
        scores = study.rows(study.EVIDENCE / "v3_output_study_scores.tsv")
        cells = {(s["run"], s["catalog"], s["method"], s["change"]): s for s in scores}
        self.assertEqual(len(scores), 52)
        self.assertEqual(len(cells), len(scores))
        for library in study.rows(study.EVIDENCE / study.HOLD):
            run = library["run"]
            for catalog in ("full", "rep"):
                original = cells[run, catalog, "legacy", "original"]
                stable = cells[run, catalog, "stable", "original"]
                self.assertEqual(int(original["targets"]), int(library["eligible"]))
                self.assertEqual(cells[run, catalog, "legacy", "order"]["alignment_changes"], "0")
                swap = cells[run, catalog, "legacy", "swap"]
                self.assertGreater(int(swap["alignment_changes"]), 0)
                self.assertEqual(int(swap["matches"])-int(original["matches"]), int(run == study.FLY))
                self.assertEqual(stable["residual"], original["residual"])
                for change in study.treatments(run):
                    raw = cells[run, catalog, "legacy", change]
                    aux = cells[run, catalog, "stable", change]
                    if change != "original":
                        self.assertNotEqual(raw["query_sha256"], original["query_sha256"])
                    for k in stable.keys() - {"change", "prep_s", "wall_s", "cpu_s", "load1"}:
                        self.assertEqual(aux[k], stable[k], (run, catalog, change, k))
                if run == study.FLY:
                    pair = cells[run, catalog, "legacy", "pair"]
                    for k in ("matches", "matches95"):
                        self.assertEqual(int(pair[k]), int(original[k]) + 1)
