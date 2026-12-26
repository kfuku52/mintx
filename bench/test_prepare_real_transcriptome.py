#!/usr/bin/env python3
"""Tests for prepare_real_transcriptome.py."""

from __future__ import annotations

import csv
import errno
import io
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

if __package__:
    from .prepare_real_transcriptome import fetch_to_cache, main
else:
    from prepare_real_transcriptome import fetch_to_cache, main


SCRIPT = Path(__file__).with_name("prepare_real_transcriptome.py")


class FetchToCacheTest(unittest.TestCase):
    url = "https://example.invalid/reference.fa.gz"

    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.cache = Path(tmp.name)
        self.dest = self.cache / "reference.fa.gz"
        self.old_tmp = self.cache / "reference.fa.gz.tmp"
        urlopen = patch("urllib.request.urlopen", return_value=io.BytesIO(b"downloaded"))
        self.urlopen = urlopen.start()
        self.addCleanup(urlopen.stop)

    def test_download_preserves_unrelated_tmp_file(self) -> None:
        self.old_tmp.write_bytes(b"unrelated")
        self.assertEqual(fetch_to_cache(self.url, self.cache), self.dest)
        self.urlopen.assert_called_once_with(self.url, timeout=120)
        self.assertEqual(self.dest.read_bytes(), b"downloaded")
        self.assertEqual(self.old_tmp.read_bytes(), b"unrelated")
        self.assertCountEqual(self.cache.iterdir(), [self.dest, self.old_tmp])

    def test_download_preserves_tmp_symlink_and_target(self) -> None:
        target = self.cache / "unrelated"
        target.write_bytes(b"original")
        self.old_tmp.symlink_to(target)
        fetch_to_cache(self.url, self.cache)
        self.assertEqual(target.read_bytes(), b"original")
        self.assertEqual(self.old_tmp.readlink(), target)
        self.assertFalse(self.dest.is_symlink())
        self.assertEqual(self.dest.read_bytes(), b"downloaded")

    def test_interrupted_copy_leaves_cache_empty(self) -> None:
        for error in (OSError, KeyboardInterrupt):
            with self.subTest(error=error):
                response = io.BytesIO()
                response.read = Mock(side_effect=[b"partial", error()])
                self.urlopen.return_value = response
                with self.assertRaises(error):
                    fetch_to_cache(self.url, self.cache)
                self.assertEqual(list(self.cache.iterdir()), [])

    def test_regular_file_and_symlink_are_cache_hits(self) -> None:
        self.dest.write_bytes(b"cached")
        self.assertEqual(fetch_to_cache(self.url, self.cache), self.dest)
        target = self.dest.rename(self.cache / "target")
        self.dest.symlink_to(target)
        self.assertEqual(fetch_to_cache(self.url, self.cache), self.dest)
        self.urlopen.assert_not_called()
        self.assertEqual(self.dest.readlink(), target)
        self.assertEqual(target.read_bytes(), b"cached")

    def test_directory_is_rejected_before_download(self) -> None:
        self.dest.mkdir()
        with self.assertRaises(SystemExit):
            fetch_to_cache(self.url, self.cache)
        self.urlopen.assert_not_called()
        self.assertTrue(self.dest.is_dir())

    def test_fifo_is_rejected_before_download(self) -> None:
        os.mkfifo(self.dest)
        with self.assertRaises(SystemExit):
            fetch_to_cache(self.url, self.cache)
        self.urlopen.assert_not_called()
        self.assertTrue(self.dest.is_fifo())

    def test_dangling_symlink_is_rejected_before_download(self) -> None:
        target = self.cache / "missing"
        self.dest.symlink_to(target)
        with self.assertRaises(SystemExit):
            fetch_to_cache(self.url, self.cache)
        self.urlopen.assert_not_called()
        self.assertEqual(self.dest.readlink(), target)
        self.assertFalse(target.exists())


class OutputSafetyTest(unittest.TestCase):
    def setUp(self) -> None:
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.fasta = self.root / "input.fa"
        self.fasta.write_bytes(b">tx gene:g\nACGT\n")
        self.outdir = self.root / "out"
        self.outdir.mkdir()
        self.transcripts = self.outdir / "real_transcripts.fa"
        self.gene_map = self.outdir / "gene_map.tsv"
        self.expression = self.outdir / "expression.tsv"
        self.metadata = self.outdir / "metadata.json"
        self.outputs = (self.transcripts, self.gene_map, self.expression, self.metadata)
        for path in self.outputs[:-1]:
            path.write_bytes(f"old {path.name}\n".encode())

    def prepare(self, *args: str, transcript: Path | str | None = None) -> int:
        argv = [
            str(SCRIPT),
            "--provider",
            "ensembl",
            "--species",
            "human",
            "--transcript-fasta",
            str(transcript or self.fasta),
            "--outdir",
            str(self.outdir),
            *args,
        ]
        with (
            patch.object(sys, "argv", argv),
            patch("urllib.request.urlopen", side_effect=AssertionError("unexpected download")),
        ):
            return main()

    def file_bytes(self) -> dict[Path, bytes]:
        return {p: p.read_bytes() for p in self.root.rglob("*") if p.is_file()}

    def clear_outputs(self) -> None:
        for path in self.outputs:
            path.unlink(missing_ok=True)

    def assert_outdir_contains(self, *paths: Path) -> None:
        self.assertCountEqual(self.outdir.iterdir(), [self.outdir / "source", *paths])

    def assert_refused(
        self, output: Path, reason: str, *args: str, transcript: Path | str | None = None
    ) -> None:
        before = self.file_bytes()
        with self.assertRaises(SystemExit) as error:
            self.prepare(*args, transcript=transcript)
        self.assertIn(str(output), str(error.exception))
        self.assertIn(reason, str(error.exception))
        self.assertEqual(self.file_bytes(), before)

    def test_force_rejects_transcript_as_output(self) -> None:
        self.transcripts.write_bytes(self.fasta.read_bytes())
        self.assert_refused(self.transcripts, "same file", "--force", transcript=self.transcripts)

    def test_force_rejects_metadata_hardlinked_to_transcript(self) -> None:
        self.metadata.hardlink_to(self.fasta)
        self.assert_refused(self.metadata, "same file", "--force")
        self.assertTrue(self.metadata.samefile(self.fasta))

    def test_force_rejects_annotation_alias_even_when_not_read(self) -> None:
        annotation = self.root / "annotation.gtf"
        annotation.symlink_to(self.gene_map)
        self.assert_refused(self.gene_map, "same file", "--force", "--annotation", str(annotation))

    def test_missing_annotation_cannot_be_created_as_output(self) -> None:
        self.assert_refused(
            self.metadata, "same file", "--force", "--annotation", str(self.metadata)
        )

    def test_force_rejects_expression_tsv_as_output(self) -> None:
        self.expression.write_bytes(b"tx\t2\n")
        self.assert_refused(
            self.expression, "same file", "--force", "--expression-tsv", str(self.expression)
        )

    def test_force_rejects_metadata_hardlinked_to_expression_gct(self) -> None:
        gct = self.root / "input.gct"
        gct.write_bytes(b"Name\tDescription\tTissue\ntx\tg\t2\n")
        self.metadata.hardlink_to(gct)
        self.assert_refused(self.metadata, "same file", "--force", "--expression-gct", str(gct))

    def test_force_rejects_cached_transcript_symlink_to_output(self) -> None:
        cache = self.outdir / "source"
        cache.mkdir()
        self.metadata.write_bytes(self.fasta.read_bytes())
        (cache / "cached.fa").symlink_to(self.metadata)
        self.assert_refused(
            self.metadata, "same file", "--force", transcript="https://example.invalid/cached.fa"
        )

    def test_force_rejects_output_hardlinked_to_cached_annotation(self) -> None:
        cache = self.outdir / "source"
        cache.mkdir()
        (cache / "cached.gtf").hardlink_to(self.gene_map)
        url = "https://example.invalid/cached.gtf"
        self.assert_refused(self.gene_map, "same file", "--force", "--annotation", url)

    def test_cache_miss_cannot_create_an_output_through_symlinked_cache_dir(self) -> None:
        (self.outdir / "source").symlink_to(self.outdir, target_is_directory=True)
        url = "https://example.invalid/metadata.json"
        self.assert_refused(self.metadata, "same file", "--force", "--annotation", url)

    def test_force_rejects_hardlinked_outputs(self) -> None:
        self.metadata.hardlink_to(self.gene_map)
        self.assert_refused(self.metadata, "same file", "--force")
        self.assertTrue(self.metadata.samefile(self.gene_map))

    def test_force_rejects_dangling_output_symlink(self) -> None:
        target = self.root / "unrelated"
        self.metadata.symlink_to(target)
        self.assert_refused(self.metadata, "symlink", "--force")
        self.assertEqual(self.metadata.readlink(), target)
        self.assertFalse(target.exists())

    def test_force_rejects_live_output_symlink(self) -> None:
        target = self.root / "unrelated"
        target.write_bytes(b"unrelated")
        self.metadata.symlink_to(target)
        self.assert_refused(self.metadata, "symlink", "--force")
        self.assertEqual(self.metadata.readlink(), target)

    def test_dangling_symlink_is_rejected_without_force(self) -> None:
        target = self.root / "missing"
        self.outdir = self.root / "empty"
        self.outdir.mkdir()
        link = self.outdir / "expression.tsv"
        link.symlink_to(target)
        self.assert_refused(link, "symlink")
        self.assertEqual(link.readlink(), target)
        self.assertFalse(target.exists())

    def test_force_rejects_directory_before_any_writes(self) -> None:
        self.metadata.mkdir()
        self.assert_refused(self.metadata, "regular file", "--force")
        self.assertTrue(self.metadata.is_dir())

    def test_force_rejects_fifo_before_any_writes(self) -> None:
        os.mkfifo(self.metadata)
        # Keep a reader open so a regression cannot block the test on open("w").
        self.addCleanup(os.close, os.open(self.metadata, os.O_RDONLY | os.O_NONBLOCK))
        self.assert_refused(self.metadata, "regular file", "--force")
        self.assertTrue(self.metadata.is_fifo())

    def test_metadata_write_failure_leaves_outputs_untouched(self) -> None:
        def fail_dump(data, handle, **kwargs):
            handle.write('{"partial":')
            raise OSError("metadata write failed")

        self.metadata.write_bytes(b"old metadata")
        for args in (("--force",), ()):
            with self.subTest(args=args):
                if not args:
                    self.clear_outputs()
                before = self.file_bytes()
                with (
                    patch.object(json, "dump", side_effect=fail_dump),
                    self.assertRaisesRegex(OSError, "metadata write failed"),
                ):
                    self.prepare(*args)
                self.assertEqual(self.file_bytes(), before)
                self.assert_outdir_contains(*(self.outputs if args else ()))

    def test_force_replaces_hardlink_and_keeps_private_modes(self) -> None:
        other = self.root / "unrelated"
        other.hardlink_to(self.gene_map)
        self.metadata.write_bytes(b"old metadata")
        modes = (0o600, 0o640, 0o640, 0o600)
        for path, mode in zip(self.outputs, modes):
            path.chmod(mode)
        self.addCleanup(os.umask, os.umask(0o022))

        self.assertEqual(self.prepare("--force"), 0)
        self.assertEqual(other.read_bytes(), b"old gene_map.tsv\n")
        self.assertFalse(other.samefile(self.gene_map))
        self.assertEqual(tuple(p.stat().st_mode & 0o777 for p in self.outputs), modes)
        self.assert_outdir_contains(*self.outputs)

    def test_force_rechecks_aliases_after_staging(self) -> None:
        dump = json.dump

        def add_alias(*args, **kwargs):
            dump(*args, **kwargs)
            self.metadata.hardlink_to(self.fasta)

        expected = self.file_bytes()
        expected[self.metadata] = self.fasta.read_bytes()
        with (
            patch.object(json, "dump", side_effect=add_alias),
            self.assertRaisesRegex(SystemExit, "same file"),
        ):
            self.prepare("--force")
        self.assertEqual(self.file_bytes(), expected)
        self.assertTrue(self.metadata.samefile(self.fasta))
        self.assert_outdir_contains(*self.outputs)

    def test_without_force_rechecks_all_names_before_installing(self) -> None:
        self.clear_outputs()
        dump = json.dump

        def create_output(data, handle, **kwargs):
            dump(data, handle, **kwargs)
            stage = Path(handle.name).parent
            self.assertEqual(stage.parent, self.outdir)
            self.assertEqual(stage.stat().st_mode & 0o077, 0)
            self.assertCountEqual(stage.iterdir(), [stage / p.name for p in self.outputs])
            self.metadata.write_bytes(b"concurrent")

        with (
            patch.object(json, "dump", side_effect=create_output),
            self.assertRaises(SystemExit) as error,
        ):
            self.prepare()
        self.assertEqual(
            str(error.exception),
            f"refusing to overwrite existing output(s): {self.metadata}; pass --force",
        )
        self.assertEqual(self.metadata.read_bytes(), b"concurrent")
        self.assert_outdir_contains(self.metadata)

    def test_without_force_never_clobbers_a_racing_install(self) -> None:
        self.clear_outputs()
        link = os.link

        def race(source, destination, **kwargs):
            self.transcripts.write_bytes(b"concurrent")
            link(source, destination, **kwargs)

        with (
            patch.object(os, "link", side_effect=race),
            self.assertRaisesRegex(SystemExit, "pass --force"),
        ):
            self.prepare()
        self.assertEqual(self.transcripts.read_bytes(), b"concurrent")
        self.assert_outdir_contains(self.transcripts)

    def test_unsupported_hardlinks_fall_back_to_copy(self) -> None:
        self.clear_outputs()
        errors = [
            OSError(errno.ENOTSUP, "unsupported"),
            OSError(errno.EOPNOTSUPP, "unsupported"),
            OSError(errno.ENOSYS, "unavailable"),
            NotImplementedError(),
        ]
        with patch.object(os, "link", side_effect=errors):
            self.assertEqual(self.prepare(), 0)
        self.assert_prepared_outputs()

    def test_copy_fallback_refuses_a_competing_file(self) -> None:
        self.clear_outputs()

        def race(source, destination, **kwargs):
            self.transcripts.write_bytes(b"concurrent")
            raise OSError(errno.ENOTSUP, "unsupported")

        with patch.object(os, "link", side_effect=race), self.assertRaises(SystemExit) as error:
            self.prepare()
        self.assertEqual(
            str(error.exception),
            f"refusing to overwrite existing output(s): {self.transcripts}; pass --force",
        )
        self.assertEqual(self.transcripts.read_bytes(), b"concurrent")
        self.assert_outdir_contains(self.transcripts)

    def test_failed_copy_removes_only_its_own_partial_file(self) -> None:
        def fail_copy(source, destination):
            destination.write(b"partial")
            if replaced:
                self.transcripts.unlink()
                self.transcripts.write_bytes(b"concurrent")
            raise OSError(errno.ENOSPC, "copy failed")

        for replaced in (False, True):
            with self.subTest(replaced=replaced):
                self.clear_outputs()
                with (
                    patch.object(os, "link", side_effect=NotImplementedError),
                    patch("shutil.copyfileobj", side_effect=fail_copy),
                    self.assertRaisesRegex(OSError, "copy failed"),
                ):
                    self.prepare()
                if replaced:
                    self.assertEqual(self.transcripts.read_bytes(), b"concurrent")
                    self.assert_outdir_contains(self.transcripts)
                else:
                    self.assert_outdir_contains()

    def test_link_io_error_does_not_fall_back_to_copy(self) -> None:
        self.clear_outputs()
        failure = OSError(errno.EIO, "link failed")
        with patch.object(os, "link", side_effect=failure), self.assertRaises(OSError) as error:
            self.prepare()
        self.assertIs(error.exception, failure)
        self.assert_outdir_contains()

    def test_regular_outputs_require_force_and_are_replaced(self) -> None:
        self.metadata.write_bytes(b"old metadata")
        self.assert_refused(self.metadata, "pass --force")
        with patch.object(os, "replace", wraps=os.replace) as replace:
            self.assertEqual(self.prepare("--force"), 0)
        self.assertEqual(replace.call_args.args[1], self.metadata)
        self.assert_prepared_outputs()

    def assert_prepared_outputs(self) -> None:
        self.assertEqual(self.fasta.read_bytes(), b">tx gene:g\nACGT\n")
        self.assertEqual(
            self.transcripts.read_bytes(),
            b">tx gene_id=g gene_symbol=. transcript_biotype=.\nACGT\n",
        )
        self.assertEqual(
            self.gene_map.read_bytes(), b"transcript_id\tgene_id\tcopy_group\ntx\tg\t.\n"
        )
        self.assertEqual(self.expression.read_bytes(), b"transcript_id\texpression_weight\ntx\t1\n")
        metadata = json.loads(self.metadata.read_text())
        self.assertEqual(metadata["records_written"], 1)
        self.assertEqual(
            metadata["outputs"],
            {
                "transcript_fasta": str(self.transcripts),
                "gene_map": str(self.gene_map),
                "expression_tsv": str(self.expression),
            },
        )
        self.assert_outdir_contains(*self.outputs)


class PrepareRealTranscriptomeTest(unittest.TestCase):
    def test_gencode_local_fasta_and_gene_gct_split(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "gencode.fa"
            fasta.write_text(
                "\n".join(
                    [
                        ">ENST000001.1|ENSG000001.2|-|-|TX1|GENEA|120|protein_coding|",
                        "ACGTACGTACGT",
                        ">ENST000002.1|ENSG000001.2|-|-|TX2|GENEA|120|protein_coding|",
                        "TGCATGCATGCA",
                        ">ENST000003.1|ENSG000002.5|-|-|TX3|GENEB|120|lncRNA|",
                        "AAAAACCCCCGGGGG",
                    ]
                )
                + "\n"
            )
            gct = root / "expr.gct"
            gct.write_text(
                "\n".join(
                    [
                        "#1.2",
                        "2\t2",
                        "Name\tDescription\tTissueA\tTissueB",
                        "ENSG000001.2\tGENEA\t90\t9",
                        "ENSG000002.5\tGENEB\t30\t3",
                    ]
                )
                + "\n"
            )
            outdir = root / "out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--provider",
                    "gencode",
                    "--species",
                    "human",
                    "--transcript-fasta",
                    str(fasta),
                    "--expression-gct",
                    str(gct),
                    "--expression-tissue",
                    "TissueA",
                    "--copy-group-source",
                    "gene",
                    "--outdir",
                    str(outdir),
                ],
                check=True,
            )

            gene_map = read_tsv(outdir / "gene_map.tsv")
            self.assertEqual(gene_map[1], ["ENST000001.1", "ENSG000001.2", "ENSG000001.2"])
            self.assertEqual(gene_map[2], ["ENST000002.1", "ENSG000001.2", "ENSG000001.2"])

            expression = dict(read_tsv(outdir / "expression.tsv")[1:])
            self.assertEqual(float(expression["ENST000001.1"]), 45.0)
            self.assertEqual(float(expression["ENST000002.1"]), 45.0)
            self.assertEqual(float(expression["ENST000003.1"]), 30.0)

            metadata = json.loads((outdir / "metadata.json").read_text())
            self.assertEqual(metadata["provider"], "gencode")
            self.assertEqual(metadata["expression"]["gene_expression_hits"], 3)

    def test_ensembl_local_fasta_and_expression_tsv(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "ensembl.fa"
            fasta.write_text(
                "\n".join(
                    [
                        ">AT5G16970.1 cdna chromosome:TAIR10:5:1:12:-1 gene:AT5G16970 gene_symbol:AER transcript_biotype:protein_coding",
                        "AGATGACTCTAT",
                        ">AT4G32100.1 cdna chromosome:TAIR10:4:1:12:-1 gene:AT4G32100 gene_symbol:BETA transcript_biotype:lncRNA",
                        "TTTTCCCCAAAA",
                    ]
                )
                + "\n"
            )
            expr = root / "expr.tsv"
            expr.write_text("id\texpression_weight\nAT5G16970\t8\nBETA\t5\n")
            outdir = root / "out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--provider",
                    "ensembl",
                    "--species",
                    "arabidopsis_thaliana",
                    "--division",
                    "plants",
                    "--transcript-fasta",
                    str(fasta),
                    "--expression-tsv",
                    str(expr),
                    "--gene-expression-mode",
                    "copy",
                    "--outdir",
                    str(outdir),
                ],
                check=True,
            )

            gene_map = read_tsv(outdir / "gene_map.tsv")
            self.assertEqual(gene_map[1], ["AT5G16970.1", "AT5G16970", "."])
            expression = dict(read_tsv(outdir / "expression.tsv")[1:])
            self.assertEqual(float(expression["AT5G16970.1"]), 8.0)
            self.assertEqual(float(expression["AT4G32100.1"]), 5.0)

    def test_ensembl_equals_metadata_supports_biotype_filter(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "ensembl_equals.fa"
            fasta.write_text(
                "\n".join(
                    [
                        ">AT5G16970.1 gene_id=AT5G16970 gene_symbol=AER transcript_biotype=protein_coding",
                        "AGATGACTCTAT",
                        ">AT4G32100.1 gene_id=AT4G32100 gene_symbol=BETA transcript_biotype=lncRNA",
                        "TTTTCCCCAAAA",
                    ]
                )
                + "\n"
            )
            outdir = root / "out"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--provider",
                    "ensembl",
                    "--species",
                    "arabidopsis_thaliana",
                    "--division",
                    "plants",
                    "--transcript-fasta",
                    str(fasta),
                    "--include-biotype",
                    "protein_coding",
                    "--outdir",
                    str(outdir),
                ],
                check=True,
            )

            gene_map = read_tsv(outdir / "gene_map.tsv")
            self.assertEqual(len(gene_map), 2)
            self.assertEqual(gene_map[1], ["AT5G16970.1", "AT5G16970", "."])
            metadata = json.loads((outdir / "metadata.json").read_text())
            self.assertEqual(metadata["records_written"], 1)
            self.assertEqual(metadata["records_skipped_biotype"], 1)


def read_tsv(path: Path) -> list[list[str]]:
    with path.open(newline="") as handle:
        return list(csv.reader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
