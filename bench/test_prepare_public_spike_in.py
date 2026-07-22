from __future__ import annotations

import gzip
import tempfile
import unittest
from pathlib import Path

from bench import prepare_public_spike_in as prepare


class PreparePublicSpikeInTests(unittest.TestCase):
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


if __name__ == "__main__":
    unittest.main()
