#!/usr/bin/env python3
"""Tests for prepare_real_transcriptome.py."""

from __future__ import annotations

import csv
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
    from .prepare_real_transcriptome import fetch_to_cache
else:
    from prepare_real_transcriptome import fetch_to_cache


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
