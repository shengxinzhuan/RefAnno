import tempfile
import unittest
from pathlib import Path

import pysam

from bench.subset_lib import subset
from refanno.evidence import parse_gff
from tests.synthetic import build_multiexon


class SubsetLibTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="refanno-subset-")
        self.root = Path(self.temp.name)
        build_multiexon(self.root)
        with pysam.AlignmentFile(str(self.root / "rna.bam")) as handle:
            self.total_reads = handle.count(until_eof=True)

    def tearDown(self):
        self.temp.cleanup()

    def test_subset_keeps_one_chromosome(self):
        out = self.root / "chr1"
        result = subset(str(self.root / "genome.fa"), str(self.root / "setA.gff3"), "chr1", str(out),
                        [str(self.root / "rna.bam")])
        self.assertEqual(result["gff_lines"], 6)
        self.assertEqual(result["bam"], {"rna.bam": self.total_reads})
        self.assertEqual(len(parse_gff(str(out / "annotation.gff3"), "subset")), 1)
        self.assertEqual(Path(out / "genome.fa").read_text().splitlines()[0], ">chr1")
        with pysam.AlignmentFile(str(out / "bam.rna.bam")) as handle:
            self.assertEqual(handle.references, ("chr1",))
            self.assertTrue(handle.has_index())

    def test_missing_chromosome_fails(self):
        with self.assertRaises(RuntimeError):
            subset(str(self.root / "genome.fa"), str(self.root / "setA.gff3"), "chrX", str(self.root / "chrX"))


if __name__ == "__main__":
    unittest.main()
