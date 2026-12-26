from __future__ import annotations

import errno
import gzip
import hashlib
import io
import os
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


class LinkOrCopyTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.source = Path(directory.name) / "source"
        self.source.write_bytes(b"original")
        self.destination = self.source.with_name("destination")

    def test_hard_link_is_created_and_reused_without_hashing(self) -> None:
        prepare.link_or_copy(self.source, self.destination)
        self.assertTrue(self.destination.samefile(self.source))
        with patch.object(prepare, "digest") as digest:
            prepare.link_or_copy(self.source, self.destination)
            digest.assert_not_called()

    def test_existing_file_is_checked_in_place(self) -> None:
        self.destination.write_bytes(self.source.read_bytes())
        original = self.destination.stat()
        prepare.link_or_copy(self.source, self.destination)
        self.assertTrue(os.path.samestat(original, self.destination.stat()))

        self.destination.write_bytes(b"different")
        with self.assertRaisesRegex(SystemExit, "non-matching input"):
            prepare.link_or_copy(self.source, self.destination)
        self.assertEqual(self.destination.read_bytes(), b"different")
        self.assertEqual(self.source.read_bytes(), b"original")

    def test_dangling_destination_does_not_create_target(self) -> None:
        other = self.source.with_name("other")
        self.destination.symlink_to(other)
        with self.assertRaisesRegex(SystemExit, "destination"):
            prepare.link_or_copy(self.source, self.destination)
        self.assertEqual(self.destination.readlink(), other)
        self.assertFalse(other.exists())

    def test_non_files_are_rejected_before_hashing(self) -> None:
        directory = self.source.with_name("directory")
        directory.mkdir()
        fifo = self.source.with_name("fifo")
        os.mkfifo(fifo)
        with patch.object(prepare, "digest", side_effect=AssertionError("unexpected hash")):
            for target in (directory, fifo):
                with self.subTest(target=target), self.assertRaisesRegex(SystemExit, target.name):
                    prepare.link_or_copy(self.source, target)
            with self.assertRaisesRegex(SystemExit, "fifo"):
                prepare.link_or_copy(fifo, self.source)

    def test_competing_writer_wins_before_link_or_copy(self) -> None:
        def occupy(destination: Path, source: Path) -> None:
            destination.write_bytes(b"other writer")
            raise OSError(code, "link failed")

        for code in (errno.EEXIST, errno.EXDEV):
            destination = self.source.with_name(f"destination-{code}")
            with self.subTest(code=code), patch.object(Path, "hardlink_to", occupy):
                with self.assertRaises(FileExistsError):
                    prepare.link_or_copy(self.source, destination)
                self.assertEqual(destination.read_bytes(), b"other writer")

    def test_cross_device_copy_preserves_contents_mode_and_time(self) -> None:
        self.source.chmod(0o640)
        os.utime(self.source, (1234567890, 1234567890))
        with patch.object(Path, "hardlink_to", side_effect=OSError(errno.EXDEV, "cross-device")):
            prepare.link_or_copy(self.source, self.destination)
        self.assertFalse(self.destination.samefile(self.source))
        self.assertEqual(self.destination.read_bytes(), b"original")
        self.assertEqual(self.destination.stat().st_mode, self.source.stat().st_mode)
        self.assertEqual(self.destination.stat().st_mtime_ns, self.source.stat().st_mtime_ns)

    def test_interrupted_copy_removes_only_its_own_file(self) -> None:
        def interrupt(src: io.BufferedReader, dst: io.BufferedWriter, **kwargs: int) -> None:
            dst.write(src.read(1))
            if replace:
                replacement = self.source.with_name("replacement")
                replacement.write_bytes(b"other writer")
                replacement.replace(self.destination)
            raise KeyboardInterrupt

        for replace in (False, True):
            with (
                self.subTest(replace=replace),
                patch.object(Path, "hardlink_to", side_effect=OSError("link unavailable")),
                patch.object(prepare.shutil, "copyfileobj", interrupt),
            ):
                with self.assertRaises(KeyboardInterrupt):
                    prepare.link_or_copy(self.source, self.destination)
                if replace:
                    self.assertEqual(self.destination.read_bytes(), b"other writer")
                else:
                    self.assertEqual(list(self.source.parent.iterdir()), [self.source])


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

    def test_invalid_cache_entries_rejected_before_hash_or_request(self, urlopen: Mock) -> None:
        directory = self.path.with_name("directory")
        directory.mkdir()
        fifo = self.path.with_name("fifo")
        os.mkfifo(fifo)
        fifo_link = self.path.with_name("fifo-link")
        fifo_link.symlink_to(fifo)
        dangling = self.path.with_name("dangling")
        dangling.symlink_to(self.part)

        with (
            patch.object(prepare, "digest", side_effect=AssertionError("unexpected hash")),
            patch("urllib.request.Request", side_effect=AssertionError("unexpected request")),
        ):
            for entry in (directory, fifo, fifo_link, dangling):
                with self.subTest(entry=entry):
                    before = entry.lstat()
                    with self.assertRaises(SystemExit) as error:
                        prepare.acquire(entry, self.url, self.expected)
                    self.assertIn(str(entry), str(error.exception))
                    self.assertTrue(os.path.samestat(before, entry.lstat()))
        urlopen.assert_not_called()
        self.assertFalse(self.part.exists())

    def test_matching_read_only_cache_file_and_link_are_reused(self, urlopen: Mock) -> None:
        self.path.write_bytes(b"new")
        self.path.chmod(0o444)
        link = self.path.with_name("link")
        link.symlink_to(self.path)
        with patch.object(prepare, "staged_output", side_effect=AssertionError("unexpected write")):
            for entry in (self.path, link):
                with self.subTest(entry=entry):
                    before = entry.lstat()
                    prepare.acquire(entry, self.url, self.expected)
                    self.assertTrue(os.path.samestat(before, entry.lstat()))
        urlopen.assert_not_called()
        self.assertEqual(link.readlink(), self.path)
        self.assertEqual(self.path.read_bytes(), b"new")

    def test_mismatched_cache_link_is_preserved_without_request(self, urlopen: Mock) -> None:
        link = self.path.with_name("link")
        link.symlink_to(self.path)
        urlopen.return_value = io.BytesIO(b"new")
        with patch("urllib.request.Request") as request:
            with self.assertRaises(SystemExit) as error:
                prepare.acquire(link, self.url, self.expected)
            self.assertIn(str(link), str(error.exception))
            request.assert_not_called()
        urlopen.assert_not_called()
        self.assertEqual(link.readlink(), self.path)
        self.assertEqual(self.path.read_bytes(), b"old")

    def test_missing_cache_entry_is_created(self, urlopen: Mock) -> None:
        self.path.unlink()
        urlopen.return_value = io.BytesIO(b"new")
        prepare.acquire(self.path, self.url, self.expected)
        urlopen.assert_called_once()
        self.assertEqual(self.path.read_bytes(), b"new")
        self.assertEqual(list(self.path.parent.iterdir()), [self.path])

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
