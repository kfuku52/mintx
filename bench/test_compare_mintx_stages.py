import contextlib
import errno
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest.mock import mock_open, patch

from bench import compare_mintx_stages as stages


REPORT = "build_ms\t1\nsimplify_ms\t0\ncompact_ms\t2\ninference_ms\t3\noutput_records\t01\n"


class CompareStagesTests(unittest.TestCase):
    def run_report(self, report, warmup):
        def measure(command, root, warmup):
            (root / "report.tsv").write_text(report, encoding="utf-8")
            for name in ("transcripts.fa", "graph.gfa", "confidence.tsv"):
                (root / name).write_bytes(b"constant")
            return {}, [(1, 42)]

        with patch.object(stages, "measure", measure):
            return stages.run(Path("dummy"), [], warmup)

    def test_optional_timings_and_report_values(self):
        for warmup in (True, False):
            with self.subTest(warmup=warmup):
                metrics, outputs = self.run_report(REPORT + "extra_ms\t0\ntotal_ms\t8\n", warmup)
                self.assertEqual(metrics["times"], dict(
                    build_ms=1, simplify_ms=0, compact_ms=2, inference_ms=3, extra_ms=0, total_ms=8,
                ))
                self.assertEqual(outputs["report"], {"output_records": "01"})
                self.assertEqual("sampled_stages" in metrics, warmup)
                if warmup:
                    self.assertEqual(metrics["sampled_stages"]["compact"], {"samples": 1, "peak_kib": 42})

    def test_leading_utf8_bom_preserves_report_and_timings(self):
        for warmup in (True, False):
            with self.subTest(warmup=warmup):
                self.assertEqual(self.run_report("\ufeff" + REPORT, warmup), self.run_report(REPORT, warmup))

    def test_missing_stage_timings(self):
        for stage in stages.STAGES:
            field = stage + "_ms"
            report = "".join(f"{name}_ms\t0\n" for name in stages.STAGES if name != stage)
            for warmup in (True, False):
                with self.subTest(warmup=warmup, field=field):
                    with self.assertRaisesRegex(ValueError, f"missing.*{field}"):
                        self.run_report(report, warmup)

    def test_invalid_report_rows(self):
        cases = [
            (REPORT + "build_ms\t9\n", "line 6.*duplicate.*build_ms"),
            ("\ufeff" + REPORT + "build_ms\t9\n", "line 6.*duplicate.*build_ms"),
            (REPORT + "output_records\t01\n", "line 6.*duplicate.*output_records"),
            (REPORT + "extra_ms\t0\nextra_ms\t1\n", "line 7.*duplicate.*extra_ms"),
            (REPORT.replace("compact_ms\t2", "compact_ms\t-2"), "line 3.*compact_ms.*nonnegative integer"),
            (REPORT + "extra_ms\t-1\n", "line 6.*extra_ms.*nonnegative integer"),
            (REPORT + "total_ms\t1.5\n", "line 6.*total_ms.*nonnegative integer"),
            (REPORT + "extra_ms\t1_0\n", "line 6.*extra_ms.*nonnegative integer"),
            (REPORT + "bad_row\n", "line 6.*bad_row"),
            (REPORT + "note\tone\ttwo\n", "line 6.*note"),
            (REPORT + "\tvalue\n", "line 6.*field"),
            (REPORT + "build_ms \t9\n", "line 6.*field.*build_ms"),
            (REPORT + "note\t\n", "line 6.*note"),
            (REPORT + "\n", "line 6.*field"),
        ]
        for report, error in cases:
            for warmup in (True, False):
                with self.subTest(warmup=warmup, report=report):
                    with self.assertRaisesRegex(ValueError, error):
                        self.run_report(report, warmup)

    def test_stage_boundaries_and_empty_intervals(self):
        times = dict(build_ms=70, simplify_ms=0, compact_ms=20, inference_ms=30, total_ms=140)
        samples = [(40, 14), (60, 6), (70, 15), (90, 13), (120, 999)]
        self.assertEqual(stages.stage_peaks(samples, times), {
            "build": {"samples": 2, "peak_kib": 14},
            "simplify": {"samples": 0, "peak_kib": None},
            "compact": {"samples": 1, "peak_kib": 15},
            "inference": {"samples": 1, "peak_kib": 13},
        })

    def test_measurement_surfaces_command_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(subprocess.CalledProcessError) as caught:
                stages.measure([sys.executable, "-c", "raise SystemExit(8)"], Path(tmp), False)
            self.assertEqual(caught.exception.returncode, 8)

    @patch.object(stages, "threading", Thread=threading.Thread)
    def test_rss_permission_denied_stops_only_the_affected_warmup(self, threads):
        command = [sys.executable, "-c", "pass"]
        stderr = io.StringIO()
        polls = [PermissionError("denied"), 42, PermissionError("denied")]
        with patch.object(stages, "resident_kib", side_effect=polls) as read_rss, contextlib.redirect_stderr(stderr):
            # Script the poll intervals so even a short-lived child gets a sampling attempt.
            threads.Event.return_value.wait.side_effect = [False, False, True]
            metrics, samples = stages.measure(command, Path.cwd(), True)
            read_rss.assert_called_once()
            self.assertEqual(len(stderr.getvalue().splitlines()), 1)
            self.assertGreater(metrics["peak_kib"], 0)
            peaks = stages.stage_peaks(samples, {s + "_ms": 1 for s in stages.STAGES})
            self.assertEqual(peaks, {s: {"samples": 0, "peak_kib": None} for s in stages.STAGES})

            threads.Event.return_value.wait.side_effect = [False, False, False, True]
            _, samples = stages.measure(command, Path.cwd(), True)
            self.assertEqual([rss for _, rss in samples], [42])
            _, samples = stages.measure(command, Path.cwd(), False)
            self.assertEqual(samples, [])
            self.assertEqual(read_rss.call_count, 3)

        warnings = stderr.getvalue().splitlines()
        self.assertEqual(len(warnings), 2)
        for warning in warnings:
            self.assertRegex(warning, "(?i)warning.*RSS.*warmup.*denied")

    @patch.object(sys, "platform", "darwin")
    @patch.object(stages, "threading", Thread=threading.Thread)
    def test_other_rss_errors_propagate(self, threads):
        threads.Event.return_value.wait.side_effect = [False, True]
        with patch.object(subprocess, "run", side_effect=FileNotFoundError("missing ps")):
            with self.assertRaisesRegex(FileNotFoundError, "missing ps"):
                stages.measure([sys.executable, "-c", "pass"], Path.cwd(), True)

    def test_hash_and_report_reject_nonregular_descriptors(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.tsv"
            path.write_text(REPORT, encoding="utf-8")
            fifo = path.with_name("fifo")
            link = path.with_name("link")
            device = path.with_name("device")
            os.mkfifo(fifo)
            link.symlink_to(fifo)
            device.symlink_to(os.devnull)
            real_open = os.open

            def open_replacement(name, flags):
                self.assertEqual(Path(name), path)
                # Fail before opening a writerless FIFO if nonblocking mode regresses.
                self.assertTrue(flags & os.O_NONBLOCK)
                return real_open(replacement, flags)

            for read in (stages.sha256, stages._read_report):
                for replacement in (fifo, link, device):
                    with self.subTest(read=read.__name__, replacement=replacement):
                        with patch.object(os, "open", open_replacement), self.assertRaises(OSError) as error:
                            read(path)
                        self.assertEqual(error.exception.errno, errno.EINVAL)
                        self.assertEqual(error.exception.filename, str(path))
                        self.assertEqual(error.exception.strerror, "not a regular file")
                        self.assertEqual(str(error.exception).count(str(path)), 1)

    def test_hash_and_report_preserve_open_permission_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.tsv"
            path.touch()
            for read in (stages.sha256, stages._read_report):
                with self.subTest(read=read.__name__):
                    denied = PermissionError("cannot open input")
                    with patch.object(os, "open", side_effect=denied), self.assertRaises(PermissionError) as error:
                        read(path)
                    self.assertIs(error.exception, denied)

    def test_permission_errors_outside_sampling_propagate(self):
        with patch.object(subprocess, "Popen", side_effect=PermissionError("cannot launch")):
            with self.assertRaisesRegex(PermissionError, "cannot launch"):
                stages.measure(["dummy"], Path.cwd(), True)
        reader = mock_open()
        reader.return_value.read.side_effect = PermissionError("cannot read report")
        with patch.object(stages, "open", reader):
            with self.assertRaisesRegex(PermissionError, "cannot read report"):
                self.run_report(REPORT, True)

    def test_execution_order_and_checks(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()):
            base = Path(tmp) / "base"
            final = Path(tmp) / "final"
            reads = Path(tmp) / "reads.fq"
            reads.write_bytes(b"test")
            program = """#!{python}
import pathlib, sys
if "--help" in sys.argv:
    sys.exit(0)
for name in ['transcripts.fa', 'graph.gfa', 'confidence.tsv']:
    pathlib.Path(name).write_text('constant')
pathlib.Path('report.tsv').write_text('build_ms\\t{build}\\nsimplify_ms\\t0\\ncompact_ms\\t0\\ninference_ms\\t0\\noutput_records\\t1\\n')
"""
            base.write_text(program.format(python=sys.executable, build=1))
            final.write_text(program.format(python=sys.executable, build=2))
            for binary in (base, final):
                binary.chmod(0o700)
            with patch.object(stages, "sha256", wraps=stages.sha256) as digest:
                result = stages.compare(base, final, reads, None, 1, "ABBA")
            hashed = [call.args[0] for call in digest.call_args_list]
            for path in (reads, base, final):
                self.assertEqual(hashed.count(path), 1)
            self.assertEqual(result["inputs"], [stages.sha256(reads)])
            self.assertEqual(result["binaries"], {"A": stages.sha256(base), "B": stages.sha256(final)})
            json.dumps(result)
            self.assertEqual([r["build"] for r in result["runs"]], list("ABABBA"))
            self.assertEqual([r["times"]["build_ms"] for r in result["runs"]], [1, 2, 1, 2, 2, 1])
            self.assertEqual([i for i,r in enumerate(result["runs"]) if "sampled_stages" in r], [0, 1])
            self.assertEqual(result["outputs"]["report"], {"output_records": "1"})
            for suffix in [
                "pathlib.Path('graph.gfa').write_bytes(b'changed')",
                "with open('report.tsv', 'a') as f: f.write('different\\t1\\n')",
            ]:
                final.write_text(program.format(python=sys.executable, build=1) + suffix)
                with self.assertRaisesRegex(ValueError, "mismatch"):
                    stages.compare(base, final, reads, reads, 4, "ABBA")

    def test_change_during_initial_hashing_stops_before_warmup(self):
        with tempfile.TemporaryDirectory() as tmp:
            reads = Path(tmp) / "reads.fq"
            binary = Path(tmp) / "mintx"
            reads.write_bytes(b"test")
            binary.write_bytes(b"original")
            sha256 = stages.sha256

            def digest(path):
                if path == reads:
                    binary.write_bytes(b"new")
                return sha256(path)

            with patch.object(stages, "sha256", digest), patch.object(stages, "run") as run:
                run.side_effect = AssertionError("unexpected warmup")
                with self.assertRaisesRegex(ValueError, "changed.*mintx"):
                    stages.compare(binary, binary, reads, None, 1, "ABBA")

    def test_cli_rejects_changes_with_identical_outputs(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()):
            root = Path(tmp).resolve()
            base, final, copy = root / "base", root / "final", root / "copy"
            left, right = root / "left", root / "right"
            argv = ["compare", "--baseline", str(base), "--candidate", str(final),
                    "-1", str(left), "-2", str(right), "--order", "ABBA"]
            for step, path, change in [
                (1, left, lambda: left.write_bytes(b"edit")),
                (2, right, right.unlink),
                (6, final, lambda: copy.replace(final)),
            ]:
                with (self.subTest(step=step), patch.object(stages, "run") as run,
                      patch.object(stages, "explicit_outputs", return_value=[])):
                    # Match the two copies' mtimes and make the same-size edit observable.
                    for file in (base, final, left, right, copy):
                        file.write_bytes(b"test")
                        os.utime(file, (1, 1))

                    def constant_run(binary, arguments, warmup):
                        if run.call_count == step:
                            change()
                        return {"wall_s": 1, "peak_kib": 1}, {}

                    run.side_effect = constant_run
                    stdout = io.StringIO()
                    with patch.object(sys, "argv", argv), contextlib.redirect_stdout(stdout):
                        with self.assertRaises(ValueError) as caught:
                            stages.main()
                    self.assertIn(str(path), str(caught.exception))
                    self.assertEqual(run.call_count, step)
                    self.assertEqual(stdout.getvalue(), "")

    @patch.object(sys, "platform", "linux")
    def test_procfs_and_exit_during_poll(self):
        with patch.object(Path, "read_bytes", return_value=b"Name:\tx\nVmRSS:\t  164 kB\n"):
            self.assertEqual(stages.resident_kib(42), 164)
        with patch.object(Path, "read_bytes", side_effect=ProcessLookupError):
            self.assertIsNone(stages.resident_kib(42))


class CompareStagesCliTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.launches = self.root / "launches"
        self.paths = {"--baseline": self.root / "A", "--candidate": self.root / "B",
                      "-1": self.root / "left.fq", "-2": self.root / "right.fq"}
        self.paths["-1"].write_bytes(b"left")
        self.paths["-2"].write_bytes(b"right")
        self.write_binary("A")
        self.write_binary("B")

    def write_binary(self, label, suffix=""):
        binary = self.root / label
        binary.write_text(f"""#!{sys.executable}
import os, sys
from pathlib import Path
if "--help" in sys.argv:
    if {label!r} == "B":
        print("--no-default-outputs")
    sys.exit(0)
assert ("--no-default-outputs" in sys.argv) == ({label!r} == "B")
with open({str(self.launches)!r}, "a") as log:
    log.write({label!r})
Path("report.tsv").write_text({REPORT!r})
for name in ("transcripts.fa", "graph.gfa", "confidence.tsv"):
    Path(name).write_bytes(b"constant")
{suffix}
""")
        binary.chmod(0o700)

    def cli(self, paths=None, *, cwd=None, stdout=subprocess.PIPE):
        self.launches.write_text("")
        args = [arg for item in (paths or self.paths).items() for arg in item]
        return subprocess.run(
            [sys.executable, "-B", stages.__file__, *args, "--order", "ABBA"],
            cwd=cwd, stdout=stdout, stderr=subprocess.PIPE, text=True, timeout=5,
        )

    def assert_failure(self, result, launches, *details):
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertNotIn("Traceback", result.stderr)
        for detail in details:
            self.assertIn(detail, result.stderr)
        self.assertEqual(self.launches.read_text(), launches)

    def test_invalid_candidate_stops_before_any_hash(self):
        with patch.object(stages, "sha256", side_effect=AssertionError("unexpected hash")):
            with self.assertRaisesRegex(ValueError, "regular file"):
                stages.compare(self.paths["--baseline"], self.root, self.paths["-1"], None, 1, "ABBA")

    def test_replacing_executable_at_same_path_refreshes_options(self):
        binary = self.paths["--baseline"]
        self.assertEqual(stages.explicit_outputs(binary), [])
        self.paths["--candidate"].replace(binary)
        self.assertEqual(stages.explicit_outputs(binary), ["--no-default-outputs"])

    def test_directory_syntax_in_each_file_argument_prevents_launch(self):
        aliases = {"--left": "-1", "--right": "-2"}
        for option in [*self.paths, *aliases]:
            paths = self.paths.copy()
            path = paths.pop(aliases.get(option, option))
            for raw in (f"{path}/", f"{path}/."):
                with self.subTest(option=option, raw=raw):
                    result = self.cli(paths | {option: raw})
                    self.assert_failure(result, "", "file path", raw)

    def test_invalid_right_stops_before_any_hash(self):
        argv = ["compare", "--baseline", str(self.paths["--baseline"]), "--candidate",
                str(self.paths["--candidate"]), "-1", str(self.paths["-1"]), "--right"]
        for raw in ("", f"{self.paths['-2']}/."):
            with self.subTest(raw=raw), patch.object(sys, "argv", [*argv, raw]):
                stderr = io.StringIO()
                with patch.object(stages, "sha256", side_effect=AssertionError("unexpected hash")):
                    with contextlib.redirect_stderr(stderr), self.assertRaises(SystemExit) as caught:
                        stages.main(check_executables=True)
                self.assertEqual(caught.exception.code, 2)
                self.assertIn(repr(raw), stderr.getvalue())

    def test_fifo_in_each_user_path_prevents_launch(self):
        fifo = self.root / "blocked.pipe"
        os.mkfifo(fifo, 0o700)
        for option in self.paths:
            with self.subTest(option=option):
                result = self.cli(self.paths | {option: fifo})
                self.assert_failure(result, "", "regular file", str(fifo))

    def test_fifo_in_each_child_file(self):
        for name in ("report.tsv", "transcripts.fa", "graph.gfa", "confidence.tsv"):
            with self.subTest(name=name):
                self.write_binary("A", f"Path({name!r}).unlink()\nos.mkfifo({name!r})")
                self.assert_failure(self.cli(), "A", "regular file", name)

    def test_invalid_candidate_prevents_launch(self):
        candidate = self.paths["--candidate"]
        candidate.chmod(0o600)
        self.assert_failure(self.cli(), "", str(candidate), "executable")
        candidate.unlink()
        self.assert_failure(self.cli(), "", str(candidate))
        candidate.symlink_to(candidate)
        self.assert_failure(self.cli(), "", str(candidate))

    def test_child_failure_context(self):
        for suffix, details in [
            ('Path("confidence.tsv").unlink()', ("confidence.tsv",)),
            ('Path("report.tsv").write_text("build_ms\\tbad\\n")',
             ("report.tsv line 1", "build_ms", "nonnegative integer")),
            ('Path("report.tsv").write_bytes(b"\\xff")', ("report.tsv", "decode")),
            ('Path("graph.gfa").write_bytes(b"changed")', ("mismatch at run 2 (b)",)),
            ('with open("report.tsv", "a") as f: f.write("note\\tchanged\\n")', ("mismatch at run 2 (b)",)),
            ("raise SystemExit(8)", (str(self.paths["--candidate"]), "exit status 8")),
        ]:
            with self.subTest(suffix=suffix):
                self.write_binary("B", suffix)
                self.assert_failure(self.cli(), "AB", *details)

    def test_closed_stdout_pipe_after_all_runs(self):
        reader, writer = os.pipe()
        os.close(reader)
        with os.fdopen(writer, "wb") as stdout:
            result = self.cli(stdout=stdout)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(self.launches.read_text(), "ABABBA")
        self.assertEqual(result.stderr.count("stdout:"), 1)
        self.assertEqual(result.stderr.splitlines()[-1], f"stdout: {os.strerror(errno.EPIPE)}")
        self.assertNotIn("Traceback", result.stderr)
        self.assertNotIn("Exception ignored", result.stderr)

    def test_abba_with_symlinks_to_regular_files(self):
        links = {}
        for option, path in self.paths.items():
            links[option] = path.with_suffix(".link")
            links[option].symlink_to(path)
        self.assert_abba(self.cli(links))

    def test_abba_with_relative_unicode_paths(self):
        paths = {}
        for option, path in self.paths.items():
            link = self.root / f"入力-{path.name}"
            link.symlink_to(path)
            paths[option] = f"./{link.name}"
        self.assert_abba(self.cli(paths, cwd=self.root))

    def assert_abba(self, result):
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.launches.read_text(), "ABABBA")
        data = json.loads(result.stdout)
        self.assertEqual(result.stdout, json.dumps(data, indent=2) + "\n")
        self.assertEqual(data["inputs"], [hashlib.sha256(b).hexdigest() for b in (b"left", b"right")])
        self.assertEqual(data["binaries"], {
            label: hashlib.sha256((self.root / label).read_bytes()).hexdigest() for label in "AB"
        })
        common = ["-t", "4", "-o", "transcripts.fa", "--gfa", "graph.gfa",
                  "--report", "report.tsv", "--component-confidence", "confidence.tsv"]
        self.assertEqual(data["options"], common)
        self.assertEqual(data["effective_options"], {
            "A": common, "B": [*common, "--no-default-outputs"],
        })
        self.assertEqual(data["outputs"], {
            "sha256": {name: hashlib.sha256(b"constant").hexdigest()
                       for name in ("transcripts.fa", "graph.gfa", "confidence.tsv")},
            "report": {"output_records": "01"},
        })
        self.assertEqual([r["build"] for r in data["runs"]], list("ABABBA"))
        self.assertEqual([r["warmup"] for r in data["runs"]], [True, True] + [False] * 4)
