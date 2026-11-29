import json
import tempfile
import unittest
from pathlib import Path

from bench.ablation_lib import collect, variant_names, write
from bench.metrics_lib import evaluate, orf_summary, to_rows, write_outputs
from bench.strata_lib import build_strata, load_strata, write_strata
from refanno.evidence import Genome
from tests.synthetic import build_multiexon
from tests.test_matching import model


def fake_genome():
    genome = Genome.__new__(Genome)
    genome.seq = {"chr1": "ATG" + "GCT" * 20000}
    return genome


class MetricsLibTests(unittest.TestCase):
    def setUp(self):
        self.reference = [
            model("R1", [(1001, 2000), (3001, 4000)], set_name="ref"),
            model("R2", [(5001, 6000), (7001, 8000)], set_name="ref"),
            model("R3", [(10001, 11000)], set_name="ref"),
            model("R4", [(20001, 21000), (22001, 23000)], set_name="ref"),
        ]
        self.predicted = [model("P1", [(1001, 2000), (3001, 4000)]), model("P2", [(5001, 6000), (7001, 8000)]),
                          model("P3", [(10001, 11000)])]

    def test_orf_summary_labels(self):
        summary = orf_summary(self.predicted, fake_genome())
        self.assertEqual(summary["n"], 3)
        self.assertEqual(summary["complete"], 0)
        self.assertEqual(sum(summary[label] for label in ("complete", "no_start", "no_stop", "no_start_no_stop",
                                                          "internal_stop", "frame_error")), 3)

    def test_evaluate_rows_and_files(self):
        strata = {"tandem": {"R1": "1", "R2": "0", "R3": "1", "R4": "0"}}
        result = evaluate(self.reference, {"refanno": self.predicted}, genome=fake_genome(), strata=strata)
        overall = result["refanno"]["overall"]
        self.assertEqual(overall["gene"]["recall"], 0.75)
        self.assertEqual(result["refanno"]["orf"]["complete"], 0)
        self.assertEqual(set(result["refanno"]["strata"]["tandem"]), {"0", "1"})
        rows = to_rows("ath", result)
        self.assertEqual(len([row for row in rows if row["stratum"] == "all"]), 5)
        self.assertEqual(len([row for row in rows if row["stratum"].startswith("tandem=")]), 8)
        orf_row = next(row for row in rows if row["level"] == "orf")
        self.assertEqual(orf_row["n_predicted"], 3)
        self.assertEqual(orf_row["precision"], 0.0)
        with tempfile.TemporaryDirectory() as temp:
            write_outputs(temp, "ath", result)
            text = (Path(temp) / "metrics.tsv").read_text()
            summary = (Path(temp) / "summary.md").read_text()
        self.assertIn("refanno", text)
        self.assertIn("| refanno | 1.000 | 0.750 | 0.857 |", summary)


class StrataLibTests(unittest.TestCase):
    def test_strata_on_synthetic_multiexon(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            build_multiexon(root)
            rows = build_strata(str(root / "setA.gff3"), {"setA": str(root / "setA.gff3"), "setB": str(root / "setB.gff3")},
                                str(root / "genome.fa"), [str(root / "rna.bam")], [str(root / "iso.bed12")])
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["gene_id"], "genesetA")
            self.assertEqual(row["isoseq_support"], 2)
            self.assertEqual(row["agreement"], 1)
            self.assertEqual(row["tandem"], 0)
            self.assertEqual(row["expressed"], 1)
            self.assertGreater(float(row["cds_depth"]), 5)
            self.assertIn(row["depth_bin"], ("(5,20]", ">20"))
            write_strata(str(root / "strata.tsv"), rows)
            loaded = load_strata(str(root / "strata.tsv"))
            self.assertEqual(set(loaded), {"agreement", "tandem", "expressed", "depth_bin"})
            self.assertEqual(loaded["agreement"], {"genesetA": "1"})


class ReferencePrepTests(unittest.TestCase):
    GFF = """##gff-version 3
chr1\tsrc\tgene\t1\t2000\t.\t+\t.\tID=g1
chr1\tsrc\tmRNA\t1\t1000\t.\t+\t.\tID=t1;Parent=g1
chr1\tsrc\tCDS\t1\t300\t.\t+\t0\tID=c1;Parent=t1
chr1\tsrc\tmRNA\t1\t2000\t.\t+\t.\tID=t2;Parent=g1
chr1\tsrc\tCDS\t1\t900\t.\t+\t0\tID=c2;Parent=t2
chr1\tsrc\tgene\t3001\t4000\t.\t-\t.\tID=g2
chr1\tsrc\tmRNA\t3001\t4000\t.\t-\t.\tID=t3;Parent=g2
chr1\tsrc\texon\t3001\t4000\t.\t-\t.\tID=e3;Parent=t3
"""

    def test_coding_and_collapsed(self):
        import subprocess, sys
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            annotation = root / "annotation.gff3"
            annotation.write_text(self.GFF)
            subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1] / "bench" / "prep_reference.py"),
                            "--annotation", str(annotation), "--out-dir", str(root / "out")],
                           check=True, capture_output=True)
            coding = (root / "out" / "coding.gff3").read_text()
            collapsed = (root / "out" / "coding.collapsed.gff3").read_text()
        self.assertIn("ID=t1", coding)
        self.assertIn("ID=t2", coding)
        self.assertNotIn("ID=t3", coding)
        self.assertIn("ID=t2", collapsed)
        self.assertNotIn("ID=t1", collapsed)
        self.assertNotIn("ID=g2", collapsed)
        self.assertEqual(collapsed.count("\tgene\t"), 1)
        self.assertEqual(collapsed.count("\tCDS\t"), 1)


class AblationLibTests(unittest.TestCase):
    def build(self, root, name, final, weak, alt, exact, supported, weak_exact):
        variant = root / name
        (variant / "validate").mkdir(parents=True)
        (variant / "summary.json").write_text(json.dumps(
            {"final_genes": final, "weak_genes": weak, "alternative_transcripts": alt}))
        (variant / "validate" / "validation_summary.json").write_text(json.dumps(
            {"groups": {"final": {"exact_rate": exact, "supported_rate": supported},
                        "weak": {"exact_rate": weak_exact}}}))

    def test_collect_orders_baseline_first_and_computes_deltas(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            self.build(root, "baseline", 100, 5, 10, 0.60, 0.80, 0.05)
            self.build(root, "no-family-rescue", 90, 0, 8, 0.62, 0.81, 0.0)
            self.build(root, "keep-locus-conflicts", 150, 6, 30, 0.34, 0.82, 0.03)
            names = variant_names(root)
            self.assertEqual(names[0], "baseline")
            self.assertEqual(names[1:], ["keep-locus-conflicts", "no-family-rescue"])
            rows = collect(root, names)
            self.assertEqual(len(rows), 3)
            rescue = next(row for row in rows if row["variant"] == "no-family-rescue")
            self.assertEqual(rescue["final_genes"], 90)
            self.assertEqual(rescue["delta_final_genes"], -10)
            self.assertEqual(rescue["delta_exact_rate"], 0.02)
            self.assertEqual(rescue["delta_supported_rate"], 0.01)
            self.assertEqual(rescue["weak_exact_rate"], 0.0)
            conflicts = next(row for row in rows if row["variant"] == "keep-locus-conflicts")
            self.assertEqual(conflicts["delta_exact_rate"], -0.26)
            path = write(root, rows)
            header = path.read_text().splitlines()[0].split("\t")
            self.assertEqual(header[0], "variant")
            self.assertIn("delta_final_genes", header)

    def test_missing_validation_keeps_row_with_blank_rates(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "baseline").mkdir()
            (root / "baseline" / "summary.json").write_text(json.dumps({"final_genes": 7}))
            rows = collect(root, ["baseline"])
            self.assertEqual(rows[0]["final_genes"], 7)
            self.assertEqual(rows[0]["final_exact_rate"], "")
            self.assertEqual(rows[0]["delta_final_genes"], 0)


if __name__ == "__main__":
    unittest.main()
