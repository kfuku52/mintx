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
    def test_failed_retry_preserves_all_three_outputs_in_both_modes(self):
        raw = b"@x/1\nACGT\n+\n!!!!\n"
        with tempfile.TemporaryDirectory() as root:
            base = Path(root)
            left, right = base / "l.gz", base / "r.gz"
            meta = {"library_layout": "PAIRED", "library_strategy": "RNA-Seq",
                    "fastq_ftp": f"{left.as_uri()};{right.as_uri()}"}
            for flag in ([], ["--atomic-generation"]):
                folder = base / ("generations" if flag else "flat")
                left.write_bytes(gzip.compress(raw))
                right.write_bytes(gzip.compress(raw.replace(b"/1", b"/2")))
                argv = ["prepare", "--accession", "test", "--outdir", str(folder), "--force", *flag]
                with patch.object(sys, "argv", argv), patch.object(prep, "fetch_ena_metadata", return_value=(meta, "test")), patch.object(prep, "normalise_ena_url", side_effect=lambda u: u), contextlib.redirect_stdout(io.StringIO()):
                    self.assertEqual(prep.main(), 0)
                    current = folder / "CURRENT"
                    first = current.read_text().strip() if flag else "."
                    paths = [folder / first / n for n in ("reads_1.fq.gz", "reads_2.fq.gz", "metadata.json")]
                    saved = [p.read_bytes() for p in paths]
                    self.assertEqual(json.loads(saved[2])["pairs_written"], 1)
                    right.write_bytes(right.read_bytes()[:-4])
                    with self.assertRaises(EOFError):
                        prep.main()
                    self.assertEqual([p.read_bytes() for p in paths], saved)
                    if flag:
                        self.assertEqual(current.read_text().strip(), first)
