import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from tests.golden import run_scenario

EXTRA_GFF = """##gff-version 3
chr1\tsynthetic\tgene\t1001\t1150\t.\t+\t.\tID=X1
chr1\tsynthetic\tmRNA\t1001\t1150\t.\t+\t.\tID=X1.t1;Parent=X1
chr1\tsynthetic\texon\t1001\t1150\t.\t+\t.\tParent=X1.t1
chr1\tsynthetic\tCDS\t1001\t1150\t.\t+\t0\tParent=X1.t1
chr1\tsynthetic\tgene\t4001\t4150\t.\t+\t.\tID=X2
chr1\tsynthetic\tmRNA\t4001\t4150\t.\t+\t.\tID=X2.t1;Parent=X2
chr1\tsynthetic\texon\t4001\t4150\t.\t+\t.\tParent=X2.t1
chr1\tsynthetic\tCDS\t4001\t4150\t.\t+\t0\tParent=X2.t1
chr1\tsynthetic\tgene\t5001\t5150\t.\t+\t.\tID=X3
chr1\tsynthetic\tmRNA\t5001\t5150\t.\t+\t.\tID=X3.t1;Parent=X3
chr1\tsynthetic\texon\t5001\t5150\t.\t+\t.\tParent=X3.t1
"""


class ValidateTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="refanno-validate-")
        self.root = Path(self.temp.name)
        self.data = self.root / "data"
        self.data.mkdir()
        self.outdir = run_scenario(self.data, "multiexon")
        (self.data / "extra.gff3").write_text(EXTRA_GFF)
        self.script = Path(__file__).resolve().parents[1] / "RefAnno.py"

    def tearDown(self):
        self.temp.cleanup()

    def validate(self, *extra):
        out = self.root / "validate"
        command = [
            sys.executable, str(self.script), "validate",
            "--gff", str(self.outdir / "final.gff3"), "--weak-gff", str(self.data / "extra.gff3"),
            "--genome", str(self.data / "genome.fa"), "--isoseq", str(self.data / "iso.bed12"),
            "--bam", str(self.data / "rna.bam"),
            "--decision-report", str(self.outdir / "decision_report.tsv"), "--outdir", str(out),
        ] + list(extra)
        result = subprocess.run(command, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (out / "validation.tsv").open() as handle:
            rows = {row["transcript_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        return out, rows, json.loads((out / "validation_summary.json").read_text())

    def test_isoseq_exact_partial_depth_and_untestable(self):
        out, rows, summary = self.validate()
        primary = rows["REFA000001-T1"]
        self.assertEqual(primary["verdict"], "exact")
        self.assertEqual(primary["isoseq_exact"], "2")
        self.assertEqual(primary["junctions_supported"], "1")
        self.assertEqual(primary["junctions_total"], "1")
        self.assertEqual(primary["evidence_class"], "isoseq_exact")
        self.assertEqual(primary["tier"], "final")
        alternative = rows["REFA000001-T2"]
        self.assertEqual(alternative["verdict"], "exact")
        self.assertEqual(alternative["isoseq_exact"], "2")
        self.assertEqual(rows["X1.t1"]["verdict"], "depth_only")
        self.assertEqual(float(rows["X1.t1"]["cds_depth"]), 12.0)
        self.assertEqual(rows["X2.t1"]["verdict"], "untestable")
        self.assertNotIn("X3.t1", rows)
        self.assertEqual(summary["inputs"], {"final": 2, "weak": 2})
        self.assertEqual(summary["noncoding_transcripts_skipped"], 1)
        self.assertEqual(summary["groups"]["final:isoseq_exact"]["exact"], 2)
        self.assertEqual(summary["groups"]["final:isoseq_exact"]["exact_rate"], 1.0)
        self.assertEqual(summary["groups"]["weak"]["testable"], 1)
        self.assertEqual(summary["groups"]["weak"]["exact_rate"], 0.0)
        with (out / "validation_by_class.tsv").open() as handle:
            by_class = {row["group"]: row for row in csv.DictReader(handle, delimiter="\t")}
        self.assertEqual(by_class["final:isoseq_exact"]["exact"], "2")

    def test_strict_thresholds_downgrade_verdicts(self):
        _, rows, _ = self.validate("--min-molecules", "3")
        self.assertEqual(rows["REFA000001-T1"]["verdict"], "partial")
        self.assertEqual(rows["REFA000001-T1"]["isoseq_junctions"], "0")
        self.assertEqual(rows["REFA000001-T1"]["short_read_junctions"], "1")

    def test_requires_evidence(self):
        result = subprocess.run([
            sys.executable, str(self.script), "validate", "--gff", str(self.outdir / "final.gff3"),
            "--genome", str(self.data / "genome.fa"), "--outdir", str(self.root / "none"),
        ], text=True, capture_output=True)
        self.assertEqual(result.returncode, 2)
        self.assertIn("至少需要一种证据", result.stderr)


if __name__ == "__main__":
    unittest.main()
