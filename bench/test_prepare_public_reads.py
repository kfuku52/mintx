import contextlib
import gzip
import http.client
import io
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
