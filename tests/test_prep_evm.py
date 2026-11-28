import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "bench" / "prep_evm.py"

GFF3 = """##gff-version 3
chr1\tx\tgene\t100\t900\t.\t+\t.\tID=g1
chr1\tx\tmRNA\t100\t900\t.\t+\t.\tID=g1.t1;Parent=g1
chr1\tx\texon\t100\t300\t.\t+\t.\tID=g1.t1.e1;Parent=g1.t1
chr1\tx\tCDS\t150\t300\t.\t+\t0\tID=g1.t1.cds;Parent=g1.t1
chr1\tx\tmRNA\t100\t900\t.\t+\t.\tID=g1.t2;Parent=g1
chr1\tx\texon\t100\t900\t.\t+\t.\tID=g1.t2.e1;Parent=g1.t2
chr1\tx\tCDS\t120\t900\t.\t+\t0\tID=g1.t2.cds;Parent=g1.t2
chr1\tx\tgene\t2000\t2500\t.\t-\t.\tID=g2
chr1\tx\tmRNA\t2000\t2500\t.\t-\t.\tID=g2.t1;Parent=g2
chr1\tx\texon\t2000\t2500\t.\t-\t.\tID=g2.t1.e1;Parent=g2.t1
chr1\tx\tCDS\t2050\t2400\t.\t-\t0\tID=g2.t1.cds;Parent=g2.t1
"""

GTF = """chr1\tx\ttranscript\t5000\t5600\t.\t+\t.\tgene_id "G3"; transcript_id "G3.t1";
chr1\tx\texon\t5000\t5200\t.\t+\t.\tgene_id "G3"; transcript_id "G3.t1";
chr1\tx\tCDS\t5050\t5200\t.\t+\t0\tgene_id "G3"; transcript_id "G3.t1";
chr1\tx\texon\t5400\t5600\t.\t+\t.\tgene_id "G3"; transcript_id "G3.t1";
chr1\tx\tCDS\t5400\t5550\t.\t+\t0\tgene_id "G3"; transcript_id "G3.t1";
"""


class PrepEvmTests(unittest.TestCase):
    def test_collapse_and_prefix(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            gff = root / "a.gff3"
            gff.write_text(GFF3)
            out = root / "prep.gff3"
            subprocess.run([sys.executable, str(SCRIPT), "--gff", f"helixer={gff}", "--out", str(out)],
                           check=True)
            text = out.read_text()
            self.assertIn("ID=helixer:g1", text)
            self.assertIn("ID=helixer:g1.t2", text)
            self.assertNotIn("g1.t1", text)
            self.assertIn("\thelixer\tgene\t", text)
            self.assertIn("ID=helixer:g2", text)

    def test_gtf_spans(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            gtf = root / "b.gtf"
            gtf.write_text(GTF)
            out = root / "prep.gff3"
            subprocess.run([sys.executable, str(SCRIPT), "--gff", f"braker={gtf}", "--out", str(out)],
                           check=True)
            lines = [l for l in out.read_text().splitlines() if not l.startswith("#")]
            gene = [l for l in lines if l.split("\t")[2] == "gene"][0]
            self.assertEqual(gene.split("\t")[3:5], ["5000", "5600"])
            mrna = [l for l in lines if l.split("\t")[2] == "mRNA"][0]
            self.assertEqual(mrna.split("\t")[3:5], ["5000", "5600"])


if __name__ == "__main__":
    unittest.main()
