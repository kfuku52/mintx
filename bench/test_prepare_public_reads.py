import contextlib
import errno
import gzip
import http.client
import io
from itertools import product
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
import urllib.error
from unittest.mock import patch

from bench import prepare_public_reads as prep


ENA_ROW = {
    "run_accession": "test",
    "library_layout": "PAIRED",
    "library_strategy": "RNA-Seq",
    "fastq_ftp": "example.invalid/1;example.invalid/2",
}


def prepare(folder, *flags, responses=None):
    argv = ["prepare", "--accession", "test", "--outdir", str(folder), *flags]
    if responses is None:
        responses = [json.dumps([ENA_ROW]).encode()]
        if "--dry-run" not in flags:
            responses.extend(gzip.compress(f"@x/{i}\nACGT\n+\n!!!!\n".encode()) for i in (1, 2))
    replies = (io.BytesIO(body) if isinstance(body, bytes) else body for body in responses)
    with (
        patch.object(sys, "argv", argv),
        patch.object(prep.urllib.request, "urlopen", side_effect=replies),
        contextlib.redirect_stdout(io.StringIO()),
    ):
        return prep.main()


class PublicReadPublicationTest(unittest.TestCase):
    def test_nonpositive_timeout_rejected_before_io(self):
        for timeout in ("0", "-1"):
            argv = ["prepare", "--accession", "test", "--outdir", "unused", "--timeout", timeout]
            with (
                self.subTest(timeout=timeout),
                patch.object(sys, "argv", argv),
                patch.object(Path, "mkdir") as mkdir,
                patch.object(prep.urllib.request, "urlopen") as urlopen,
            ):
                with self.assertRaisesRegex(SystemExit, "--timeout must be positive"):
                    prep.main()
                mkdir.assert_not_called()
                urlopen.assert_not_called()

    def test_metadata_transport_errors_keep_cause_without_response_body(self):
        for operation, error, reason in (
            ("open", urllib.error.URLError("host unreachable"), "host unreachable"),
            ("open", urllib.error.URLError(TimeoutError()), "timed out.*--timeout"),
            ("open", urllib.error.HTTPError("https://example.invalid", 503, "Unavailable", {}, None), "HTTP 503"),
            ("open", http.client.BadStatusLine("private payload"), "BadStatusLine"),
            ("open", TimeoutError(), "timed out"),
            ("read", TimeoutError("read timed out"), "timed out"),
            ("read", http.client.IncompleteRead(b"private payload", 7), "incomplete"),
            ("read", ConnectionResetError("connection reset"), "connection reset"),
        ):
            with self.subTest(error=error), patch.object(prep.urllib.request, "urlopen") as urlopen:
                if operation == "open":
                    urlopen.side_effect = error
                else:
                    urlopen.return_value.__enter__.return_value.read.side_effect = error
                message = f"test: .*{operation} ENA .*metadata.*{reason}"
                with self.assertRaisesRegex(SystemExit, message) as caught:
                    prep.fetch_ena_metadata("test", 5)
                self.assertIs(caught.exception.__cause__, error)
                self.assertNotIn("private payload", str(caught.exception))

    def test_ena_requires_one_exact_run_in_well_formed_rows(self):
        match = {"run_accession": "test"}
        other = {"run_accession": "TEST"}

        def fetch(body):
            with patch.object(prep.urllib.request, "urlopen", return_value=io.BytesIO(body)):
                return prep.fetch_ena_metadata("test", 1)[0]

        self.assertEqual(fetch(json.dumps([other, match]).encode()), match)
        for rows, reason in (
            ([], "no ENA"),
            ([other], "run_accession.*TEST"),
            ([other, other], "run_accession"),
            ([match, match], "ambiguous"),
            (match, "list"),
            ([match, None], "row 2"),
            ([{}], "run_accession"),
            ([{"run_accession": " "}], "run_accession"),
            ([match, {"run_accession": 123}], "run_accession"),
            ([dict(match, fastq_ftp=123)], "fastq_ftp"),
        ):
            with self.subTest(rows=rows), self.assertRaisesRegex(SystemExit, f"test: .*{reason}"):
                fetch(json.dumps(rows).encode())
        for body in (b"invalid JSON", b"\xff"):
            with self.subTest(body=body), self.assertRaisesRegex(SystemExit, "test: .*JSON"):
                fetch(body)

    def test_fastq_keeps_comments_quality_and_line_endings(self):
        record = ["@x/1 comment\r\n", "ACGT\r\n", "+x/1 comment\r\n", "@+!~"]
        self.assertEqual(prep.read_fastq_record(io.StringIO("".join(record))), record)

    def test_rejects_invalid_fastq_records(self):
        for record, reason in (
            ("x\nAC\n+\n!!\n", "header"),
            ("@\nAC\n+\n!!\n", "name"),
            ("@ comment\nAC\n+\n!!\n", "name"),
            ("@/1\nAC\n+\n!!\n", "name"),
            ("@x\nAC\n-\n!!\n", "separator"),
            ("@x\n\n+\n\n", "empty"),
            ("@x\nAC\n+\n!\n", "length"),
            ("@x\nAC\n+\n!!!\n", "length"),
            ("@x\nAC\n+\n", "truncated"),
        ):
            with self.subTest(record=record), self.assertRaisesRegex(RuntimeError, reason):
                prep.read_fastq_record(io.StringIO(record))

    def test_output_conflicts_precede_network_and_staging(self):
        exists = "subset already exists.*--force"
        invalid = "not a regular file"
        for flags, name, create, reason in (
            ((), "reads_1.fq.gz", Path.touch, exists),
            ((), "reads_2.fq.gz", Path.touch, exists),
            (("--atomic-generation",), "CURRENT", Path.touch, exists),
            (("--force",), "reads_2.fq.gz", Path.mkdir, invalid),
            (("--atomic-generation", "--force"), "CURRENT", Path.mkdir, invalid),
            ((), "metadata.json", Path.mkdir, invalid),
            (("--dry-run",), "metadata.json", lambda path: path.symlink_to("missing"), invalid),
            (("--dry-run",), "metadata.preview.json", Path.mkdir, invalid),
            (("--dry-run", "--atomic-generation", "--force"), "metadata.preview.json", Path.mkdir, invalid),
        ):
            with self.subTest(flags=flags, name=name), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                path = folder / name
                create(path)
                if name == "metadata.preview.json":
                    (folder / "metadata.json").write_bytes(b"previous")
                argv = ["prepare", "--accession", "test", "--outdir", root, *flags]
                with (
                    patch.object(sys, "argv", argv),
                    patch.object(prep.urllib.request, "urlopen", side_effect=TimeoutError) as urlopen,
                    patch.object(prep, "mkdtemp") as stage,
                    self.assertRaisesRegex(SystemExit, reason) as caught,
                ):
                    prep.main()
                self.assertIn(str(path), str(caught.exception))
                urlopen.assert_not_called()
                stage.assert_not_called()

    def test_subset_appearing_during_metadata_lookup_stops_before_staging(self):
        for flags, name in (((), "reads_2.fq.gz"), (("--atomic-generation",), "CURRENT")):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                path = folder / name

                def responses():
                    path.write_bytes(b"competing subset")
                    yield json.dumps([ENA_ROW]).encode()
                    yield TimeoutError()

                with (
                    patch.object(prep, "mkdtemp") as stage,
                    self.assertRaisesRegex(SystemExit, f"{name}.*already exists.*--force"),
                ):
                    prepare(folder, *flags, responses=responses())
                stage.assert_not_called()
                self.assertEqual(path.read_bytes(), b"competing subset")

    def test_recheck_destinations_when_publishing(self):
        for flags, name in (
            (("--force",), "metadata.json"),
            (("--atomic-generation", "--force"), "CURRENT"),
            (("--dry-run", "--atomic-generation"), "metadata.preview.json"),
        ):
            with self.subTest(flags=flags), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                path = folder / name
                report = folder / "metadata.json"

                def stage(**kwargs):
                    if "--dry-run" in flags:
                        report.write_bytes(b"competing report")
                    path.symlink_to("missing")
                    return tempfile.mkdtemp(**kwargs)

                with (
                    patch.object(prep, "mkdtemp", side_effect=stage),
                    patch.object(os, "replace", wraps=os.replace) as replace,
                    self.assertRaisesRegex(SystemExit, f"{name}.*not a regular file"),
                ):
                    prepare(folder, *flags)
                replace.assert_not_called()
                self.assertTrue(path.is_symlink())
                if "--dry-run" in flags:
                    self.assertEqual(report.read_bytes(), b"competing report")
                self.assertEqual(set(folder.iterdir()), {path, report} if "--dry-run" in flags else {path})

    def test_flat_conflict_preserves_previous_files(self):
        names = ("reads_1.fq.gz", "reads_2.fq.gz", "metadata.json")
        for name, create_conflict in (
            ("metadata.json", Path.mkdir),
            ("metadata.json", os.mkfifo),
            ("reads_2.fq.gz", lambda path: path.symlink_to(".")),
            ("reads_1.fq.gz", lambda path: path.symlink_to("missing")),
        ):
            with self.subTest(name=name, conflict=create_conflict), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                conflict = folder / name
                create_conflict(conflict)
                saved = {folder / n: f"previous {n}".encode() for n in names if n != name}
                for path, content in saved.items():
                    path.write_bytes(content)
                with self.assertRaisesRegex(SystemExit, name):
                    prepare(folder, "--force")
                self.assertEqual(set(folder.iterdir()), {*saved, conflict})
                self.assertFalse(conflict.is_file())
                for path, content in saved.items():
                    self.assertEqual(path.read_bytes(), content)

    def test_flat_subset_after_dry_run_and_force_over_regular_link(self):
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            meta = folder / "metadata.json"
            self.assertEqual(prepare(folder, "--dry-run"), 0)
            self.assertEqual(json.loads(meta.read_bytes())["pairs_written"], 0)
            (folder / "CURRENT").mkdir()
            self.assertEqual(prepare(folder), 0)
            self.assertEqual(json.loads(meta.read_bytes())["pairs_written"], 1)
            with self.assertRaisesRegex(SystemExit, "subset already exists"):
                prepare(folder)
            left = folder / "reads_1.fq.gz"
            target = folder / "old"
            target.write_bytes(b"original")
            left.unlink()
            left.symlink_to(target)
            self.assertEqual(prepare(folder, "--force"), 0)
            self.assertTrue(left.is_file())
            self.assertFalse(left.is_symlink())
            self.assertEqual(target.read_bytes(), b"original")

    def test_flat_rechecks_both_reads_after_staging_before_any_install(self):
        subset = prep.subset_paired_fastq
        for name in ("reads_1.fq.gz", "reads_2.fq.gz"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                other = folder / name
                meta = folder / "metadata.json"
                meta.write_bytes(b"previous")

                def stage(*args, **kwargs):
                    pairs = subset(*args, **kwargs)
                    other.write_bytes(b"competing read")
                    return pairs

                with (
                    patch.object(prep, "subset_paired_fastq", side_effect=stage),
                    patch.object(os, "link", wraps=os.link) as link,
                    patch.object(os, "replace", wraps=os.replace) as replace,
                    self.assertRaisesRegex(SystemExit, f"{name}.*already exists.*--force"),
                ):
                    prepare(folder)
                link.assert_not_called()
                replace.assert_not_called()
                self.assertEqual(set(folder.iterdir()), {other, meta})
                self.assertEqual(other.read_bytes(), b"competing read")
                self.assertEqual(meta.read_bytes(), b"previous")

    def test_flat_checks_metadata_before_linking_either_read(self):
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            meta = folder / "metadata.json"
            meta.mkdir()
            with (
                patch.object(os, "link", wraps=os.link) as link,
                self.assertRaisesRegex(SystemExit, "metadata.json.*not a regular file"),
            ):
                prepare(folder)
            link.assert_not_called()
            self.assertEqual(set(folder.iterdir()), {meta})

    def test_flat_competing_read_at_either_install_is_never_overwritten(self):
        link = os.link
        for name, fallback in product(("reads_1.fq.gz", "reads_2.fq.gz"), (False, True)):
            with self.subTest(name=name, fallback=fallback), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                other = folder / name
                meta = folder / "metadata.json"
                meta.write_bytes(b"previous")

                def race(source, target):
                    if target == other:
                        other.write_bytes(b"competing read")
                    if fallback:
                        raise OSError(errno.ENOTSUP, "hard links unsupported")
                    link(source, target)

                with (
                    patch.object(os, "link", side_effect=race),
                    self.assertRaisesRegex(SystemExit, f"{name}.*already exists.*--force") as caught,
                ):
                    prepare(folder)
                self.assertIsInstance(caught.exception.__cause__, FileExistsError)
                self.assertEqual(set(folder.iterdir()), {other, meta})
                self.assertEqual(other.read_bytes(), b"competing read")
                self.assertEqual(meta.read_bytes(), b"previous")

    def test_flat_copies_staged_bytes_when_links_are_unsupported(self):
        for code in {errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOSYS}:
            with self.subTest(code=code), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                meta = folder / "metadata.json"
                prepare(folder, "--dry-run")
                staged = {}

                def unsupported(source, target):
                    staged[target] = source.read_bytes()
                    raise OSError(code, "hard links unsupported")

                with patch.object(os, "link", side_effect=unsupported):
                    self.assertEqual(prepare(folder), 0)
                reads = {folder / f"reads_{i}.fq.gz" for i in (1, 2)}
                self.assertEqual(set(folder.iterdir()), {meta, *reads})
                self.assertEqual({path: path.read_bytes() for path in reads}, staged)
                self.assertEqual(json.loads(meta.read_bytes())["pairs_written"], 1)

    def test_flat_interrupted_copy_rolls_back_only_own_files(self):
        copy = prep.copyfileobj
        for swap in (False, True):
            with self.subTest(swap=swap), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                right = folder / "reads_2.fq.gz"
                meta = folder / "metadata.json"
                meta.write_bytes(b"previous")

                def interrupt(source, output):
                    if Path(output.name) != right:
                        return copy(source, output)
                    output.write(source.read(1))
                    output.flush()
                    if swap:
                        replacement = folder / "other"
                        replacement.write_bytes(b"replacement")
                        replacement.replace(right)
                    raise OSError("copy interrupted")

                with (
                    patch.object(os, "link", side_effect=OSError(errno.ENOSYS, "unsupported")),
                    patch.object(prep, "copyfileobj", side_effect=interrupt),
                    self.assertRaisesRegex(OSError, "copy interrupted"),
                ):
                    prepare(folder)
                self.assertEqual(set(folder.iterdir()), {meta, right} if swap else {meta})
                if swap:
                    self.assertEqual(right.read_bytes(), b"replacement")
                self.assertEqual(meta.read_bytes(), b"previous")

    def test_link_permission_errors_and_generation_failures_propagate(self):
        for flags, code in (
            ([], errno.EPERM),
            ([], errno.EACCES),
            (["--atomic-generation"], errno.ENOTSUP),
        ):
            with self.subTest(flags=flags, code=code), tempfile.TemporaryDirectory() as root:
                error = OSError(code, "link failed")
                with patch.object(os, "link", side_effect=error), self.assertRaises(OSError) as caught:
                    prepare(Path(root), *flags)
                self.assertIs(caught.exception, error)
                self.assertEqual(list(Path(root).iterdir()), [])

    def test_flat_second_install_failure_leaves_replaced_first_read(self):
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            left = folder / "reads_1.fq.gz"
            meta = folder / "metadata.json"
            meta.write_bytes(b"previous")
            link = os.link

            def install(source, target):
                if target == left:
                    return link(source, target)
                replacement = folder / "other"
                replacement.write_bytes(b"replacement")
                replacement.replace(left)
                raise PermissionError("second install failed")

            with (
                patch.object(os, "link", side_effect=install),
                self.assertRaisesRegex(PermissionError, "second install failed"),
            ):
                prepare(folder)
            self.assertEqual(set(folder.iterdir()), {left, meta})
            self.assertEqual(left.read_bytes(), b"replacement")
            self.assertEqual(meta.read_bytes(), b"previous")

    def test_flat_failed_metadata_commit_rolls_back_only_own_links(self):
        for swap in (False, True):
            with self.subTest(swap=swap), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                left = folder / "reads_1.fq.gz"
                right = folder / "reads_2.fq.gz"
                meta = folder / "metadata.json"
                prepare(folder, "--dry-run")
                previous = meta.read_bytes()

                def fail_commit(source, target):
                    self.assertEqual(target, meta)
                    self.assertTrue(left.is_file() and right.is_file())
                    if swap:
                        # Following this symlink would mistake it for our link.
                        right.unlink()
                        right.symlink_to(source.parent / right.name)
                    raise OSError("metadata commit failed")

                with (
                    patch.object(os, "replace", side_effect=fail_commit),
                    self.assertRaisesRegex(OSError, "metadata commit failed"),
                ):
                    prepare(folder)
                self.assertEqual(set(folder.iterdir()), {meta, right} if swap else {meta})
                self.assertEqual(right.is_symlink(), swap)
                self.assertEqual(meta.read_bytes(), previous)

    def test_flat_rollback_preserves_replacement_between_check_and_removal(self):
        rename = os.rename
        for newer in (False, True):
            with self.subTest(newer=newer), tempfile.TemporaryDirectory() as root:
                folder = Path(root)
                left = folder / "reads_1.fq.gz"
                other = folder / "other"
                other.write_bytes(b"replacement")
                warnings = io.StringIO()

                def race(source, target):
                    if source == left:
                        rename(other, left)
                    rename(source, target)
                    if source == left and newer:
                        left.write_bytes(b"newer")

                with (
                    patch.object(os, "replace", side_effect=OSError("metadata failed")),
                    patch.object(os, "rename", side_effect=race),
                    contextlib.redirect_stderr(warnings),
                    self.assertRaisesRegex(OSError, "metadata failed"),
                ):
                    prepare(folder)
                if newer:
                    (saved,) = folder.glob(".mintx-rollback-*/reads_1.fq.gz")
                    self.assertEqual(set(folder.iterdir()), {left, saved.parent})
                    self.assertEqual(saved.read_bytes(), b"replacement")
                    self.assertEqual(left.read_bytes(), b"newer")
                    self.assertIn(str(saved), warnings.getvalue())
                else:
                    self.assertEqual(set(folder.iterdir()), {left})
                    self.assertEqual(left.read_bytes(), b"replacement")
                    self.assertEqual(warnings.getvalue(), "")

    def test_preview_and_generation_only_check_their_own_destinations(self):
        with tempfile.TemporaryDirectory() as root:
            folder = Path(root)
            (folder / "metadata.json").mkdir()
            preview = folder / "metadata.preview.json"
            current = folder / "CURRENT"
            current.symlink_to("missing")
            self.assertEqual(prepare(folder, "--dry-run"), 0)
            self.assertEqual(json.loads(preview.read_bytes())["pairs_written"], 0)
            preview.unlink()
            os.mkfifo(folder / "pipe")
            preview.symlink_to("pipe")
            saved = set(folder.iterdir())
            for flag, path in (("--dry-run", preview), ("--atomic-generation", current)):
                with self.subTest(flag=flag):
                    with self.assertRaisesRegex(SystemExit, path.name):
                        prepare(folder, flag, "--force")
                    self.assertEqual(set(folder.iterdir()), saved)
            self.assertTrue(preview.is_fifo())
            self.assertTrue(current.is_symlink())
            current.unlink()
            self.assertEqual(prepare(folder, "--atomic-generation"), 0)
            self.assertTrue((folder / current.read_text().strip() / "metadata.json").is_file())

    def test_failed_retry_preserves_all_three_outputs_in_both_modes(self):
        raw = b"@x/1\nACGT\n+\n!!!!\n"
        mate = raw.replace(b"/1", b"/2")
        report = json.dumps([ENA_ROW]).encode()

        with tempfile.TemporaryDirectory() as root:
            for flag in ([], ["--atomic-generation"]):
                folder = Path(root) / ("generations" if flag else "flat")
                flags = ["--force", *flag]
                left = gzip.compress(raw + raw)
                right = gzip.compress(mate + mate.replace(b"!!!!", b"!"))
                initial = (report, left, right)
                self.assertEqual(prepare(folder, *flags, "--max-pairs", "1", responses=initial), 0)
                published = set(folder.iterdir())
                current = folder / "CURRENT"
                first = current.read_text().strip() if flag else "."
                paths = [folder / first / n for n in ("reads_1.fq.gz", "reads_2.fq.gz", "metadata.json")]
                saved = [p.read_bytes() for p in paths]
                self.assertEqual(json.loads(saved[2])["pairs_written"], 1)
                self.assertEqual([gzip.decompress(data) for data in saved[:2]], [raw, mate])
                for responses, error, reason in (
                    ((TimeoutError("timed out"),), SystemExit, "test: .*ENA .*metadata.*timed out"),
                    ((report, TimeoutError("FASTQ timeout")), TimeoutError, "FASTQ timeout"),
                    ((json.dumps([ENA_ROW, ENA_ROW]).encode(),), SystemExit, "ambiguous"),
                    ((report, gzip.compress(raw), gzip.compress(mate)[:-4]), EOFError, "end-of-stream"),
                    ((report, left, right), RuntimeError, "length"),
                    ((report, gzip.compress(b""), gzip.compress(b"")), RuntimeError, "empty"),
                    ((report, left, gzip.compress(mate)), RuntimeError, "different positions"),
                    ((report, left, gzip.compress(mate.replace(b"x", b"y"))), RuntimeError, "names"),
                ):
                    with self.subTest(mode=flag, reason=reason):
                        with self.assertRaisesRegex(error, reason):
                            prepare(folder, *flags, responses=responses)
                        self.assertEqual(set(folder.iterdir()), published)
                        self.assertEqual([p.read_bytes() for p in paths], saved)
                        if flag:
                            self.assertEqual(current.read_text().strip(), first)
