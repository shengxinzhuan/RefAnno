import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


def gene(gene_id, blocks, attributes):
    start, end = blocks[0][0], blocks[-1][1]
    lines = [f"chr1\tRefAnno\tgene\t{start}\t{end}\t.\t+\t.\tID={gene_id};{attributes}"]
    lines.append(f"chr1\tRefAnno\tmRNA\t{start}\t{end}\t.\t+\t.\tID={gene_id}-T1;Parent={gene_id}")
    for index, (cds_start, cds_end) in enumerate(blocks, 1):
        lines.append(f"chr1\tRefAnno\tCDS\t{cds_start}\t{cds_end}\t.\t+\t0\tID={gene_id}-T1.CDS.{index};Parent={gene_id}-T1")
    return "\n".join(lines) + "\n"


def gff(*genes):
    return "##gff-version 3\n" + "".join(genes)


def reference():
    return gff(
        gene("R1", [(1001, 2000), (3001, 4000)], "Note=R1"),
        gene("R2", [(10001, 11000), (12001, 13000), (14001, 15000)], "Note=R2"),
        gene("R3", [(20001, 21000)], "Note=R3"),
        gene("R4", [(40001, 41000), (42001, 43000)], "Note=R4"),
    )


class CalibrateTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="refanno-calibrate-")
        self.root = Path(self.temp.name)
        (self.root / "final.gff3").write_text(gff(
            gene("G1", [(1001, 2000), (3001, 4000)],
                 "evidence_class=isoseq_exact;junctions_supported=1;junctions_total=1"),
            gene("G2", [(10001, 11000), (12001, 13000)],
                 "evidence_class=short_read_partial;junctions_supported=1;junctions_total=1"),
            gene("G3", [(30001, 31000)], "evidence_class=annotation_only;junctions_supported=0;junctions_total=0;"
                                          "flag_review=internal_stop"),
        ))
        (self.root / "weak.gff3").write_text(gff(
            gene("W1", [(40001, 41000), (42001, 43000)],
                 "evidence_class=family_indirect;junctions_supported=0;junctions_total=1;flag_review=tandem_family_support"),
        ))
        (self.root / "ref.gff3").write_text(reference())
        self.script = Path(__file__).resolve().parents[1] / "RefAnno.py"

    def tearDown(self):
        self.temp.cleanup()

    def calibrate(self, *extra):
        out = self.root / "calib"
        command = [
            sys.executable, str(self.script), "calibrate", "--gff", str(self.root / "final.gff3"),
            "--weak-gff", str(self.root / "weak.gff3"), "--reference", str(self.root / "ref.gff3"),
            "--outdir", str(out),
        ] + list(extra)
        result = subprocess.run(command, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        with (out / "calibration_by_class.tsv").open() as handle:
            by_class = {(row["tier"], row["evidence_class"]): row for row in csv.DictReader(handle, delimiter="\t")}
        with (out / "calibration_by_band.tsv").open() as handle:
            by_band = {(row["tier"], row["band"]): row for row in csv.DictReader(handle, delimiter="\t")}
        with (out / "per_gene.tsv").open() as handle:
            per_gene = {row["gene_id"]: row for row in csv.DictReader(handle, delimiter="\t")}
        return out, by_class, by_band, per_gene, json.loads((out / "calibration.json").read_text())

    def test_precision_per_evidence_class_and_band(self):
        out, by_class, by_band, per_gene, data = self.calibrate()
        self.assertEqual(data["overall"]["gene_precision"], 0.75)
        self.assertEqual(data["overall"]["gene_recall"], 0.75)
        self.assertEqual(by_class[("final", "isoseq_exact")]["n"], "1")
        self.assertEqual(by_class[("final", "isoseq_exact")]["precision"], "1.0")
        self.assertAlmostEqual(float(by_class[("final", "isoseq_exact")]["wilson95_low"]), 0.2065, places=3)
        self.assertEqual(by_class[("final", "isoseq_exact")]["wilson95_high"], "1.0")
        self.assertEqual(by_class[("final", "short_read_partial")]["contained"], "1")
        self.assertEqual(by_class[("final", "short_read_partial")]["precision"], "0.0")
        self.assertEqual(by_class[("final", "annotation_only")]["unmatched"], "1")
        self.assertEqual(by_class[("weak", "family_indirect")]["precision"], "1.0")
        self.assertEqual({key[1] for key in by_band}, {"green", "yellow", "red", "gray"})
        self.assertEqual(by_band[("final", "green")]["exact"], "1")
        self.assertEqual(by_band[("final", "red")]["n"], "1")
        self.assertEqual(per_gene["G3"]["score"], "50")
        self.assertEqual(per_gene["G2"]["score"], "550")
        self.assertEqual(per_gene["W1"]["score"], "220")
        self.assertEqual(per_gene["G2"]["status"], "contained")
        self.assertEqual(per_gene["G2"]["reference_genes"], "R2")

    def test_subset_restricts_recall_denominator(self):
        (self.root / "subset.txt").write_text("R1\nR3\n")
        _, _, _, _, data = self.calibrate("--subset", str(self.root / "subset.txt"))
        self.assertEqual(data["overall"]["reference_genes"], 2)
        self.assertEqual(data["inputs"]["subset"], 2)
        self.assertEqual(data["overall"]["gene_recall"], 0.5)


if __name__ == "__main__":
    unittest.main()
