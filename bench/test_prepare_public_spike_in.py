from __future__ import annotations

import gzip
import hashlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from bench import prepare_public_spike_in as prepare


class PreparePublicSpikeInTests(unittest.TestCase):
    def test_atomic_write_text_leaves_tmp_link_alone(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "output"
            other = Path(root) / "other"
            other.write_text("keep")
            scratch = Path(root) / "output.tmp"
            scratch.symlink_to(other)

            prepare.atomic_write_text(path, "new\n")

            self.assertEqual(path.read_bytes(), b"new\n")
            self.assertEqual(path.stat().st_mode, other.stat().st_mode)
            self.assertEqual(scratch.readlink(), other)
            self.assertEqual(other.read_text(), "keep")

    def test_failed_text_write_preserves_both_files(self) -> None:
        def fail_write(file: Path, text: str) -> None:
            file.write_bytes(text[:1].encode())
            raise OSError("write failed")

        with tempfile.TemporaryDirectory() as root:
            path = Path(root) / "output"
            scratch = Path(root) / "output.tmp"
            path.write_text("old")
            scratch.write_text("keep")
            with patch.object(Path, "write_text", fail_write):
                with self.assertRaisesRegex(OSError, "write failed"):
                    prepare.atomic_write_text(path, "new")
            self.assertEqual(path.read_text(), "old")
            self.assertEqual(scratch.read_text(), "keep")
            self.assertEqual(set(Path(root).iterdir()), {path, scratch})

    def test_build_transcripts_handles_both_strands(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            gtf = Path(root) / "truth.gtf.gz"
            with gzip.open(gtf, "wt") as handle:
                handle.write(
                    'c\tx\texon\t1\t3\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
                    'c\tx\texon\t7\t9\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
                    'c\tx\texon\t2\t4\t.\t-\t.\tgene_id "g2"; transcript_id "t2";\n'
                    'c\tx\texon\t8\t10\t.\t-\t.\tgene_id "g2"; transcript_id "t2";\n'
                )
            sequences, genes = prepare.build_transcripts({"c": "AAACCCGGGT"}, gtf)
            self.assertEqual(sequences["t1"], "AAAGGG")
            self.assertEqual(sequences["t2"], "ACCGTT")
            self.assertEqual(genes, {"t1": "g1", "t2": "g2"})

    def test_paired_fastq_validation(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            left = Path(root) / "left.fq.gz"
            right = Path(root) / "right.fq.gz"
            with gzip.open(left, "wt") as handle:
                handle.write("@r/1\nACGT\n+\nIIII\n")
            with gzip.open(right, "wt") as handle:
                handle.write("@r/2\nTGCA\n+\nIIII\n")
            self.assertEqual(prepare.validate_paired_fastq(left, right), (1, 8))


@patch("urllib.request.urlopen")
class AcquireTests(unittest.TestCase):
    url = "https://example.invalid/file"
    expected = {"sha256": hashlib.sha256(b"new").hexdigest()}

    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "file"
        self.path.write_bytes(b"old")
        self.part = self.path.with_name("file.part")

    def test_download_and_cache_hit_preserve_part_file(self, urlopen: Mock) -> None:
        self.part.write_bytes(b"keep")
        urlopen.return_value = io.BytesIO(b"new")
        prepare.acquire(self.path, self.url, self.expected)
        prepare.acquire(self.path, self.url, self.expected)
        urlopen.assert_called_once()
        self.assertEqual(self.path.read_bytes(), b"new")
        self.assertEqual(self.path.stat().st_mode, self.part.stat().st_mode)
        self.assertEqual(self.part.read_bytes(), b"keep")
        self.assertEqual(set(self.path.parent.iterdir()), {self.path, self.part})

    def test_download_ignores_dangling_part_link(self, urlopen: Mock) -> None:
        other = self.path.with_name("other")
        self.part.symlink_to(other)
        urlopen.return_value = io.BytesIO(b"new")
        prepare.acquire(self.path, self.url, self.expected)
        self.assertEqual(self.path.read_bytes(), b"new")
        self.assertEqual(self.part.readlink(), other)
        self.assertFalse(other.exists())

    def test_interrupted_download_discards_partial_bytes(self, urlopen: Mock) -> None:
        response = urlopen.return_value.__enter__.return_value
        response.read.side_effect = [b"partial", KeyboardInterrupt]
        with self.assertRaises(KeyboardInterrupt):
            prepare.acquire(self.path, self.url, self.expected)
        self.assertEqual(self.path.read_bytes(), b"old")
        self.assertEqual(list(self.path.parent.iterdir()), [self.path])

    def test_checksum_mismatch_preserves_files(self, urlopen: Mock) -> None:
        self.part.symlink_to(self.path)
        urlopen.return_value = io.BytesIO(b"wrong")
        with self.assertRaisesRegex(SystemExit, "checksum mismatch") as error:
            prepare.acquire(self.path, self.url, self.expected)
        self.assertIn(hashlib.sha256(b"wrong").hexdigest(), str(error.exception))
        self.assertEqual(self.path.read_bytes(), b"old")
        self.assertEqual(self.part.readlink(), self.path)
        self.assertEqual(set(self.path.parent.iterdir()), {self.path, self.part})


if __name__ == "__main__":
    unittest.main()
