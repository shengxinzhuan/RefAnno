import tempfile
import unittest
from pathlib import Path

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


if __name__ == "__main__":
    unittest.main()
