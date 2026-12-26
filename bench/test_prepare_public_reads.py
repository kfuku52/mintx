import contextlib
import gzip
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

from bench import prepare_public_reads as prep


class PublicReadPublicationTest(unittest.TestCase):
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

    def test_failed_retry_preserves_all_three_outputs_in_both_modes(self):
        raw = b"@x/1\nACGT\n+\n!!!!\n"
        mate = raw.replace(b"/1", b"/2")
        meta = {"run_accession": "test", "library_layout": "PAIRED", "library_strategy": "RNA-Seq",
                "fastq_ftp": "example.invalid/1;example.invalid/2"}
        report = json.dumps([meta]).encode()

        def prepare(argv, *bodies):
            with (
                patch.object(sys, "argv", argv),
                patch.object(prep.urllib.request, "urlopen", side_effect=map(io.BytesIO, bodies)),
                contextlib.redirect_stdout(io.StringIO()),
            ):
                return prep.main()

        with tempfile.TemporaryDirectory() as root:
            for flag in ([], ["--atomic-generation"]):
                folder = Path(root) / ("generations" if flag else "flat")
                argv = ["prepare", "--accession", "test", "--outdir", str(folder), "--force", *flag]
                left = gzip.compress(raw + raw)
                right = gzip.compress(mate + mate.replace(b"!!!!", b"!"))
                self.assertEqual(prepare([*argv, "--max-pairs", "1"], report, left, right), 0)
                published = set(folder.iterdir())
                current = folder / "CURRENT"
                first = current.read_text().strip() if flag else "."
                paths = [folder / first / n for n in ("reads_1.fq.gz", "reads_2.fq.gz", "metadata.json")]
                saved = [p.read_bytes() for p in paths]
                self.assertEqual(json.loads(saved[2])["pairs_written"], 1)
                self.assertEqual([gzip.decompress(data) for data in saved[:2]], [raw, mate])
                for responses, error, reason in (
                    ((json.dumps([meta, meta]).encode(),), SystemExit, "ambiguous"),
                    ((report, gzip.compress(raw), gzip.compress(mate)[:-4]), EOFError, "end-of-stream"),
                    ((report, left, right), RuntimeError, "length"),
                    ((report, gzip.compress(b""), gzip.compress(b"")), RuntimeError, "empty"),
                    ((report, left, gzip.compress(mate)), RuntimeError, "different positions"),
                    ((report, left, gzip.compress(mate.replace(b"x", b"y"))), RuntimeError, "names"),
                ):
                    with self.subTest(mode=flag, reason=reason):
                        with self.assertRaisesRegex(error, reason):
                            prepare(argv, *responses)
                        self.assertEqual(set(folder.iterdir()), published)
                        self.assertEqual([p.read_bytes() for p in paths], saved)
                        if flag:
                            self.assertEqual(current.read_text().strip(), first)
