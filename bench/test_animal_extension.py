"""Offline tests for the three single-trial animal jobs."""
import contextlib
import functools
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile
import unittest
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import animal_extension as animal
import run_real_rnaseq_assemblers as runner
from phase1_plan import LOCK, ROOT, RUNNER, SEED, TOOLS, sha
from phase1_worker import read, save


SCRIPT = ROOT / "bench/animal_node.sh"
ACC = "GCF_000001215.4"
RUN = "DRR351377"


def fastqs(spots=("a", "b", "c", "d"), quality="II"):
    row = dict(run=RUN, accession=ACC, organism="eukaryote", ena_read_count="999")
    for i in (1, 2):
        path = Path(f"{RUN}_{i}.fastq.gz")
        with gzip.open(path, "wt") as stream:
            for pos, spot in enumerate(spots):
                flag = "Y" if (pos, i) == (1, 2) else "N"
                stream.write(f"@{spot}/{i} {i}:{flag}:0:1\nAC\n+\n{quality}\n")
        row[f"r{i}_url"] = "data/" + path.name
        row[f"r{i}_md5"] = hashlib.md5(path.read_bytes()).hexdigest()
        row[f"r{i}_bytes"] = str(path.stat().st_size)
    return row


def references():
    Path("assembly_report.txt").write_text("# header\n1\t.\t.\t.\t.\t.\torg1\tnon-nuclear\n")
    with gzip.open("genomic.fna.gz", "wt") as genome:
        genome.write(">chr description\nAC\n>org1\nAC\n>org2\nAC\n>scaffold\nAC\n")
    with gzip.open("genomic.gff.gz", "wt") as gff, gzip.open("rna.fna.gz", "wt") as rna:
        gff.write("##gff-version 3\nchr\t.\tregion\t1\t2\t.\t+\t.\tgbkey=Src;genome=chromosome\n"
                  "org2\t.\tregion\t1\t2\t.\t+\t.\tgbkey=Src;genome=mitochondrion\n"
                  "scaffold\t.\tregion\t1\t2\t.\t+\t.\tgbkey=Src\n")
        for name, placements in [(f"tx{i}", ["chr"]) for i in range(101)] + [
                ("other", ["scaffold"]), ("report", ["org1"]), ("annotation", ["org2"]),
                ("mixed", ["chr", "org2"]), ("unassigned", [])]:
            rna.write(f">{name} description\nAC\n")
            for chrom in placements:
                gff.write(f"{chrom}\t.\tmRNA\t1\t2\t.\t+\t.\tID=rna;transcript_id={name}\n")
    inputs = {}
    for name in animal.REFERENCE_FILES:
        data = Path(name).read_bytes()
        inputs[name] = dict(name=ACC + "_build_" + name, bytes=len(data),
                            md5=hashlib.md5(data).hexdigest(), sha256=hashlib.sha256(data).hexdigest())
    save("reference.json", dict(assembly=ACC, inputs=inputs))


class Scratch(unittest.TestCase):
    def setUp(self):
        directory = self.enterContext(tempfile.TemporaryDirectory())
        self.enterContext(contextlib.chdir(directory))


class Inputs(Scratch):
    def test_panel_order(self):
        panel = Path("panel.json")
        panel.write_bytes(subprocess.check_output(
            [sys.executable, "-B", ROOT / "bench/eukaryote_panel.py", "animals", "--json"]))
        with mock.patch.object(animal, "ROOT", Path.cwd()):
            for task, (run, acc) in enumerate([(RUN, ACC), ("SRR2029856", "GCF_052040795.2"),
                                               ("SRR32903297", "GCF_000001635.27")], 1):
                row = animal.dataset(task, run, acc)
                self.assertEqual((row["run"], row["accession"], row["organism"]), (run, acc, "eukaryote"))
            for task in (0, 2, 4):
                with self.assertRaises(ValueError):
                    animal.dataset(task, RUN, ACC)
            with self.assertRaises(ValueError):
                animal.dataset(1, RUN, "GCF_wrong")
            fly, fish, mouse = sorted(read(panel), key=lambda row: row["run"])
            for bad in ([fly, fish], [fly, fish, fish], [fly, fish, dict(mouse, accession=ACC)],
                        [fly, fish, dict(mouse, run_accession=RUN)], [fly, fish, dict(mouse, gcf=ACC)],
                        [fly, fish, dict(mouse, library_layout="SINGLE")]):
                panel.write_text(json.dumps(bad))
                with self.assertRaises(ValueError):
                    animal.dataset(1, RUN, ACC)

    def test_passing_nested_samples(self):
        self.assertEqual((animal.SMALL, animal.TARGET, SEED), (1_000_000, 5_000_000, 20261221))
        row = fastqs()
        qc = animal.prepare(row, Path("reads"), 1, 3)
        self.assertEqual(qc, read("reads/qc.json"))
        self.assertEqual((qc["status"], qc["seed"], qc["total"], qc["passing"]), ("ok", SEED, 4, 3))
        self.assertEqual(qc["lengths"], [{"2": 3}] * 2)
        for i in (1, 2):
            self.assertEqual(qc["raw"][i-1]["sha256"], sha(f"{RUN}_{i}.fastq.gz"))
            large = Path(f"reads/3_{i}.fq").read_text()
            self.assertIn(Path(f"reads/1_{i}.fq").read_text(), large)
            self.assertEqual([h[:2] for h in large.splitlines()[::4]], ["@a", "@c", "@d"])
            for size in ("1", "3"):
                self.assertEqual(qc["samples"][size]["sha256"][i-1], sha(f"reads/{size}_{i}.fq"))
        short = animal.prepare(row, Path("short"), 1, 4)
        self.assertEqual((short["status"], short["shortfall"]), ("shortfall", 1))
        self.assertFalse(Path("short").exists())

    def test_reject_bad_mates(self):
        row = fastqs()
        for key, value, reason in [("r1_bytes", "1", "bytes"), ("r2_md5", "0"*32, "MD5"),
                                   ("r1_url", row["r2_url"], "identity")]:
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, reason):
                animal.prepare({**row, key: value}, Path("out"), 1, 2)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            animal.prepare(fastqs(("a", "a", "b")), Path("out"), 1, 2)
        with self.assertRaisesRegex(ValueError, "Phred"):
            animal.prepare(fastqs(quality="I "), Path("out"), 1, 2)

    def test_reference_and_nuclear_ids(self):
        references()
        with self.assertRaisesRegex(ValueError, "identity"):
            animal.reference("GCF_wrong")
        meta = animal.reference(ACC)
        ids, info = animal.nuclear_ids()
        self.assertEqual(set(ids), {"other"} | {f"tx{i}" for i in range(101)})
        self.assertEqual((info["non_nuclear"], info["unassigned"]), (["org1", "org2"], 1))
        for field in ("name", "md5", "sha256", "bytes"):
            damaged = read("reference.json")
            damaged["inputs"]["rna.fna.gz"][field] = 0 if field == "bytes" else "invalid"
            Path("reference.json").write_text(json.dumps(damaged))
            with self.subTest(field=field), self.assertRaises(ValueError):
                animal.reference(ACC)
            Path("reference.json").write_text(json.dumps(meta))
        with gzip.open("genomic.gff.gz", "at") as gff:
            gff.write("absent\t.\tmRNA\t1\t2\t.\t+\t.\ttranscript_id=tx0\n")
        with self.assertRaisesRegex(ValueError, "unknown GFF"):
            animal.nuclear_ids()


class Trials(Scratch):
    """Keep the real worker. Simulate just the external process boundary."""
    def setUp(self):
        super().setUp()
        references()
        self.row = fastqs()
        self.plan = read(LOCK)
        self.calls = []
        self.outcomes = {}
        Path("mintx").write_bytes(b"test binary")
        animal.CURRENT.write_bytes(b"supplemental binary")
        Path("tmp").mkdir()
        Path("evidence").mkdir()
        self.enterContext(mock.patch.object(animal, "SMALL", 1))
        self.enterContext(mock.patch.object(animal, "TARGET", 2))
        self.enterContext(mock.patch.object(animal.worker, "TARGET", 2))
        self.enterContext(mock.patch.object(animal, "prepare", functools.partial(animal.prepare, small=1, target=2)))
        self.enterContext(mock.patch.object(subprocess, "run", self.process))
        self.enterContext(contextlib.redirect_stdout(io.StringIO()))
        self.errors = self.enterContext(contextlib.redirect_stderr(io.StringIO()))

    def process(self, command, **kwargs):
        args = list(map(str, command))
        self.calls.append(args)
        if args[0] == str(animal.CURRENT.absolute()):
            self.assertEqual(animal.worker.TARGET, 2)
            if args[1] == "--version":
                return subprocess.CompletedProcess(args, 0, self.outcomes.get("version", "mintx 0.7.2"))
            work = kwargs["cwd"]
            self.assertEqual(kwargs["timeout"], 180 * 60)
            (work / "scratch.bin").write_bytes(b"scratch")
            output = args[args.index("-o") + 1]
            status = self.outcomes.get((work.name, output))
            if status == "timeout":
                raise subprocess.TimeoutExpired(args, kwargs["timeout"])
            for flag in ("-o", "--component-confidence", "--representatives", "--representative-map",
                         "--report", "--quant-out", "--ranking"):
                if flag in args and not (flag == "--ranking" and status == "missing"):
                    name = args[args.index(flag) + 1]
                    (work / name).write_text(work.name + name)
            return subprocess.CompletedProcess(args, int(status == "failed"))
        if args[:2] == ["salmon", "index"]:
            self.assertEqual(animal.worker.TARGET, 2)
            Path("db/idx").mkdir()
            Path("db/idx/hash.bin").write_bytes(b"index")
        elif args[:2] == ["salmon", "quant"]:
            Path("quant/aux_info").mkdir(parents=True)
            save("quant/aux_info/meta_info.json", dict(library_types=["IU"], percent_mapped=90))
            Path("quant/quant.sf").write_text("Name\tTPM\ntx0\t1\ntx1\t0.9\nmixed\t5\n")
        elif args[0] == "minimap2":
            kwargs["stdout"].write(b"q\t100\t0\t100\t+\ttx0\t100\t0\t100\t100\t100\t60\n")
        elif args[:2] == ["samtools", "flagstat"]:
            primary = 0 if self.outcomes.get(self.tool) == "error" else 2 * self.depth
            flags = {"QC-passed reads": {"primary": primary, "properly paired": 2}}
            return subprocess.CompletedProcess(args, 0, json.dumps(flags).encode())
        elif args[1] == str(ROOT / RUNNER):
            return self.assemble(args)
        else:
            raise AssertionError(args)
        return subprocess.CompletedProcess(args, 0)

    def assemble(self, args):
        self.tool = tool = args[args.index("--tools") + 1]
        self.assertFalse(Path("result").exists())
        self.assertEqual(list(Path("tmp").iterdir()), [])
        self.assertEqual(list(Path("trial-3").iterdir()), [])
        for file in ("tmp/stale", "result/tmp/work.raw", "trial-3/partial.sam",
                     f"result/logs/assemblers/{tool}.log"):
            Path(file).parent.mkdir(parents=True, exist_ok=True)
            Path(file).write_text("log or scratch")
        fa = Path(f"result/assemblies/{tool}.fa")
        fa.parent.mkdir()
        fa.write_text(">q\n" + "A"*100 + "\n")
        status = self.outcomes.get(tool, "ok")
        if status == "error":
            status = "ok"  # the remapping check will fail
        binary = self.plan["external"].get(tool, dict(sha256=sha("mintx"), version="mintx 0.3.11"))
        metrics = dict(tool=tool, status=status, version=binary["version"], tool_sha256=binary["sha256"],
                       left_sha256=sha(args[args.index("--left")+1]),
                       right_sha256=sha(args[args.index("--right")+1]),
                       assembly_sha256=sha(fa), runner_sha256=sha(ROOT / RUNNER), command="test")
        runner.write_rows(Path("result/metrics/assembler_resources.tsv"), [metrics])
        Path("result/metadata").mkdir()
        save("result/metadata/assembler_commands.json", [metrics])
        return subprocess.CompletedProcess(args, int(status != "ok"))

    def benchmark(self, nested=False):
        self.depth = 1 if nested else 2
        extra = ["nested", sha(animal.CURRENT)] if nested else []
        job = dict(job_id="7", cpu_model="cpu", **animal.job_settings(extra))
        save("evidence/job.json", job)
        return animal.benchmark(self.plan, self.row, job)

    def check_success(self, depth):
        self.assertEqual(self.benchmark(nested=depth == 1), 0, self.errors.getvalue())
        self.assertEqual(animal.worker.TARGET, 2)
        left, right = [f"reads/{depth}_{i}.fq" for i in (1, 2)]
        index, quant = [args for args in self.calls if args[0] == "salmon"]
        self.assertIn("--keepDuplicates", index)
        self.assertEqual(quant[-6:], ["-1", left, "-2", right, "-o", "quant"])
        self.assertEqual(read("evidence/eligible.json"), ["tx0"])
        self.assertEqual(read("evidence/input.json")["job_sha256"], sha("evidence/job.json"))
        for name in ("job", "input", "report"):
            self.assertEqual(read(f"evidence/{name}.json")["depth"], depth)
        self.assertEqual(read("evidence/report.json")["sample_sha256"]["1"],
                         [sha(f"reads/1_{i}.fq") for i in (1, 2)])
        runners = [args for args in self.calls if args[1] == str(ROOT / RUNNER)]
        self.assertEqual([args[args.index("--tools")+1] for args in runners], list(TOOLS))
        alignments = [args for args in self.calls if args[0] == "minimap2"]
        self.assertEqual(len(alignments), 3 * len(TOOLS))
        self.assertEqual([args[-2:] for args in alignments if "-ax" in args], [[left, right]] * len(TOOLS))
        for tool, args in zip(TOOLS, runners):
            self.assertEqual(args[args.index("--mintx-bin")+1], "mintx")
            self.assertEqual(args[args.index("--timeout-minutes")+1], "180")
            self.assertEqual(args[-4:], ["--left", left, "--right", right])
            dest = Path("evidence") / tool
            report = read(dest / "report.json")
            self.assertEqual(report["depth"], depth)
            self.assertEqual((report["cpu_model"], report["trial"], report["warmup"]), ("cpu", 3, False))
            self.assertEqual(report["input_sha256"], sha("evidence/input.json"))
            self.assertEqual(report["quality"]["bi95"]["one_to_one"], 1)
            self.assertEqual(report["quality"]["properly_paired_fraction"], 1 / depth)
            self.assertEqual(report["metrics"]["assembly_sha256"], sha(dest / (tool + ".fa")))
            self.assertEqual({p.name for p in dest.iterdir()}, {"assembler_commands.json",
                             "assembler_resources.tsv", "report.json", tool + ".log", tool + ".fa"})

    def test_all_success(self):
        self.check_success(2)
        self.assertFalse(Path("evidence/current").exists())
        self.assertFalse(any(args[0] == str(animal.CURRENT.absolute()) for args in self.calls))

    def test_nested(self):
        independent = animal.prepare(self.row, Path("independent"))
        self.check_success(1)
        summary = read("evidence/report.json")
        self.assertEqual(summary["current"], {"2": "ok", "1": "ok"})
        recorded = []
        for depth in ("2", "1"):
            dest = Path("evidence/current") / depth
            report = read(dest / "report.json")
            self.assertEqual(report["depth"], int(depth))
            self.assertEqual(report["binary"], dict(sha256=sha(animal.CURRENT), version="mintx 0.7.2"))
            self.assertEqual(report["sample_sha256"], independent["samples"][depth]["sha256"])
            self.assertEqual(report["sample_sha256"], summary["sample_sha256"][depth])
            modes = ["protein", "supported"] if depth == "2" else ["protein"]
            choices = [(mode, recovery) for mode in modes for recovery in ("off", "balanced", "sensitive")]
            files = {"full.fa", "rep.fa", "confidence.tsv", "map.tsv", "report.tsv"}
            if depth == "2":
                files.add("quant.tsv")
            files.update(f"{m}-{r}.{ext}" for m, r in choices for ext in ("fa", "tsv"))
            self.assertEqual(files | {"report.json"}, {p.name for p in dest.iterdir()})
            for step in report["commands"]:
                recorded.append(step["command"])
                self.assertEqual(step["returncode"], 0)
                self.assertGreaterEqual(step["seconds"], 0)
                self.assertGreaterEqual(step["cpu_seconds"], 0)
                for name, digest in step["sha256"].items():
                    self.assertEqual(digest, sha(dest / name))
                    files.remove(name)
            self.assertFalse(files)
            assembly, *selections = [step["command"] for step in report["commands"]]
            self.assertEqual(assembly[1], "assemble")
            options = dict(zip(assembly[2::2], assembly[3::2], strict=True))
            self.assertEqual(options.pop("--quant-out", None), "quant.tsv" if depth == "2" else None)
            self.assertEqual(options, {
                "--threads": "4", "--organism": "eukaryote", "--genetic-code": "1", "--orf-starts": "atg",
                "--high-depth": "auto", "--fragment-storage": "auto", "-o": "full.fa",
                "-1": str(Path(f"reads/{depth}_1.fq").absolute()),
                "-2": str(Path(f"reads/{depth}_2.fq").absolute()),
                "--component-confidence": "confidence.tsv", "--representatives": "rep.fa",
                "--representative-map": "map.tsv", "--report": "report.tsv"})
            for (mode, recovery), args in zip(choices, selections, strict=True):
                self.assertEqual(args[1], "select")
                options = dict(zip(args[2::2], args[3::2], strict=True))
                self.assertEqual(options.pop("--recovery", None), None if recovery == "off" else recovery)
                self.assertEqual(options.pop("--fragment-counts", None),
                                 "quant.tsv" if mode == "supported" else None)
                self.assertEqual(options, {"--transcripts": "full.fa", "--support": "confidence.tsv",
                                           "--coding-map": "map.tsv", "--assembly-report": "report.tsv",
                                           "--ranking": f"{mode}-{recovery}.tsv", "-o": f"{mode}-{recovery}.fa"})
        current = [i for i, a in enumerate(self.calls) if a[0] == str(animal.CURRENT.absolute())
                   and a[1] != "--version"]
        self.assertEqual(recorded, [self.calls[i] for i in current])
        self.assertLess(current[-1], next(i for i, a in enumerate(self.calls) if a[1] == str(ROOT / RUNNER)))

    def test_current_errors_do_not_block_independent_work(self):
        self.outcomes = {("current-2", "full.fa"): "failed", ("current-1", "protein-off.fa"): "missing",
                         ("current-1", "protein-balanced.fa"): "timeout"}
        self.assertEqual(self.benchmark(nested=True), 1)
        summary = read("evidence/report.json")
        self.assertEqual(summary["status"], "failed")
        self.assertEqual(summary["current"], {"2": "error", "1": "error"})
        self.assertEqual(summary["trials"], dict.fromkeys(TOOLS, "ok"))
        large, = read("evidence/current/2/report.json")["commands"]
        self.assertEqual(large["returncode"], 1)
        self.assertFalse(Path("evidence/current/2/full.fa").exists())
        _, missing, timed, last = read("evidence/current/1/report.json")["commands"]
        self.assertIn("protein-off.tsv", missing["error"])
        self.assertIn("TimeoutExpired", timed["error"])
        self.assertEqual(last["status"], "ok")
        self.assertFalse(any(p.suffix in (".fq", ".gz", ".bin") for p in Path("evidence").rglob("*")))

    def test_current_identity(self):
        with self.assertRaisesRegex(ValueError, "SHA256"):
            animal.job_settings(["nested", sha("mintx")])
        self.assertEqual(self.calls, [])
        self.outcomes["version"] = "mintx 0.3.11"
        with self.assertRaisesRegex(ValueError, "version"):
            animal.job_settings(["nested", sha(animal.CURRENT)])

    def test_restore_depth_on_error(self):
        with mock.patch.object(animal, "trials", side_effect=RuntimeError("trial interrupted")):
            with self.assertRaisesRegex(RuntimeError, "trial interrupted"):
                self.benchmark(nested=True)
        self.assertEqual(animal.worker.TARGET, 2)

    def test_failure_timeout_and_scoring_exception_continue(self):
        self.outcomes = dict(zip(TOOLS, ["failed", "timeout", "error", "ok"]))
        self.assertEqual(self.benchmark(), 1)
        self.assertEqual(read("evidence/report.json")["trials"], self.outcomes)
        self.assertIn("incomplete remap", self.errors.getvalue())
        for tool, status in self.outcomes.items():
            dest = Path("evidence") / tool
            self.assertEqual(read(dest / "report.json")["status"], status)
            self.assertEqual((dest / (tool + ".fa")).exists(), status in ("ok", "error"))
            self.assertTrue((dest / (tool + ".log")).is_file())
        self.assertFalse(Path("result").exists() or Path("trial-3").exists())
        self.assertFalse(any(p.suffix in (".sam", ".paf", ".raw", ".bin", ".fq", ".gz")
                             for p in Path("evidence").rglob("*")))

    def test_shortfall_keeps_qc_and_stops_before_indexing(self):
        self.row = fastqs(("a", "b"))
        with self.assertRaisesRegex(ValueError, "only 1 passing"):
            self.benchmark()
        self.assertEqual(read("evidence/qc.json")["shortfall"], 1)
        self.assertEqual(self.calls, [])


class Launcher(Scratch):
    def test_syntax(self):
        subprocess.run(["bash", "-n", SCRIPT], check=True)

    def test_launch_modes(self):
        save("panel.json", [])
        with tarfile.open("code.tgz", "w:gz") as bundle:
            bundle.add(SCRIPT, "bench/animal_node.sh")
            bundle.add("panel.json")
        frozen, current = Path.cwd() / "frozen", Path.cwd() / "current"
        frozen.write_text("frozen")
        current.write_text("current")
        code, digest = sha("code.tgz"), sha(current)
        # Stand in for the site, image and frozen assets. Check the real bundle
        # and supplemental digest, and capture both isolated invocations.
        script = r"""
            stat() { echo xfs; }
            df() { printf 'Avail\n90000000000\n'; }
            source() { :; }
            module() { :; }
            apptainer() { [[ $1 == --version ]]; }
            rsync() {
                [[ $2 == --bwlimit=20480 ]] || return 1
                if [[ $1 == -L && $# == 4 ]]; then cp "$3" "$4"; fi
            }
            sha256sum() {
                read -r hash file
                case $file in
                    image.sif|bench/mintx) cmp "$stage/frozen" "$file" ;;
                    *) echo "$hash  $file" | command sha256sum "$@" ;;
                esac
            }
            env() {
                local args="$*"
                [[ $(ulimit -s) == 8192 && $args == *" APPTAINERENV_OMP_STACKSIZE=4M "* ]] || return 1
                cmp "$stage/frozen" bench/mintx
                if [[ -n $current_sha ]]; then
                    [[ -x bench/mintx-current ]] || return 1
                    cmp "$stage/current" bench/mintx-current
                else
                    [[ ! -e bench/mintx-current ]] || return 1
                fi
                echo "${args##*/project/bench/}"
            }
            . "$0"
        """
        cases = [([], "complete"), (["nested", current, digest], "complete"),
                 (["nested", current, "0"*64], "current"), (["nested"], "bootstrap"),
                 (["other", current, digest], "bootstrap"), (["nested", "relative", digest], "bootstrap"),
                 (["nested", current, "bad"], "bootstrap")]
        for job, (extra, phase) in enumerate(cases, 1):
            env = dict(os.environ, JOB_ID=str(job), SGE_TASK_ID="1", TMPDIR=str(Path.cwd()),
                       QUEUE="mjobs.q", NSLOTS="4", NHOSTS="1")
            proc = subprocess.run(["bash", "-c", script, SCRIPT, code, frozen, "/tl", frozen, *extra],
                                  env=env, capture_output=True)
            with tarfile.open(f"animal-{RUN}-1-{job}.tar.gz") as archive:
                info = json.load(archive.extractfile("./node.json"))
                log = archive.extractfile("./node.log").read().decode()
            self.assertEqual(info["phase"], phase, log)
            self.assertEqual(proc.returncode == 0, phase == "complete", log)
            if phase == "complete":
                suffix = f" nested {digest}" if extra else ""
                for action in ("isolation", "run"):
                    self.assertIn(f"animal_extension.py {action} 1 {RUN} {ACC} {job} {code}{suffix}\n", log)

    def test_bad_bundle_archived_without_overwrite(self):
        Path("code.tgz").write_bytes(b"corrupt")
        env = dict(os.environ, JOB_ID="41", SGE_TASK_ID="1", TMPDIR=str(Path.cwd()),
                   QUEUE="mjobs.q", NSLOTS="4", NHOSTS="1")
        # Simulate the scheduler filesystem and bounded local transfers only.
        script = """
            stat() { echo xfs; }
            df() { printf 'Avail\\n90000000000\\n'; }
            rsync() { [[ $1 == -L && $2 == --bwlimit=20480 ]] && cp "$3" "$4"; }
            . "$0"
        """
        args = ["bash", "-c", script, SCRIPT, "0"*64, "/mintx", "/tl", "/image"]
        proc = subprocess.run(args, env=env, capture_output=True)
        self.assertNotEqual(proc.returncode, 0)
        archive, = Path.cwd().glob("*.tar.gz")
        self.assertFalse(list(Path.cwd().glob(".animal-*")))
        self.assertEqual(archive.name, f"animal-{RUN}-1-41.tar.gz")
        with tarfile.open(archive) as tar:
            info = json.load(tar.extractfile("./node.json"))
            self.assertEqual((info["phase"], info["exit"]), ("code", proc.returncode))
            self.assertIn(b"code.tgz", tar.extractfile("./node.log").read())
        digest = sha(archive)
        retry = subprocess.run(args, env=env, capture_output=True)
        self.assertNotEqual(retry.returncode, 0)
        self.assertIn(b"could not save", retry.stderr)
        self.assertEqual(sha(archive), digest)


if __name__ == "__main__":
    unittest.main()
