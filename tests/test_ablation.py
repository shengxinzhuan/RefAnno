import csv
import functools
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from tests.synthetic import build_multiexon, build_single_exon


class AblationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix="refanno-ablation-")
        self.root = Path(self.temp.name)
        self.script = Path(__file__).resolve().parents[1] / "RefAnno.py"

    def tearDown(self):
        self.temp.cleanup()

    def run_refanno(self, builder, name, *extra):
        data = self.root / name
        data.mkdir()
        builder(data)
        outdir = self.root / f"{name}_out"
        command = [
            sys.executable, str(self.script), "--set", f"setA={data / 'setA.gff3'}",
            "--set", f"setB={data / 'setB.gff3'}", "--genome", str(data / "genome.fa"),
            "--bam", str(data / "rna.bam"), "--threads", "2", "--outdir", str(outdir),
        ] + [item.format(root=data) for item in extra]
        result = subprocess.run(command, text=True, capture_output=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return outdir, json.loads((outdir / "summary.json").read_text())

    def read_tsv(self, path):
        with path.open() as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    def test_no_family_rescue_drops_rescued_member(self):
        _, baseline = self.run_refanno(build_single_exon, "base", "--miniprot-gff", "{root}/evidence.gff3")
        outdir, ablated = self.run_refanno(build_single_exon, "ablated", "--miniprot-gff", "{root}/evidence.gff3",
                                           "--no-family-rescue")
        self.assertEqual(baseline["genes"], 4)
        self.assertEqual(baseline["tandem_family_retained_genes"], 1)
        self.assertEqual(ablated["genes"], 3)
        self.assertEqual(ablated["tandem_family_retained_genes"], 0)
        dup1 = next(row for row in self.read_tsv(outdir / "decision_events.tsv") if row["source_model"] == "setA|dup1.t1")
        self.assertEqual(dup1["outcome"], "dropped")
        self.assertEqual(dup1["reason"], "unique_no_evidence")
        self.assertEqual(self.read_tsv(outdir / "family_rescues.tsv"), [])
        self.assertTrue(json.loads((outdir / "run_manifest.json").read_text())["parameters"]["no_family_rescue"])

    def test_no_splice_scores_removes_weak_splice_flag(self):
        with (self.root / "scores.tsv").open("w") as out:
            out.write("chr1\t1150\t+\tD\t0\nchr1\t2000\t+\tA\t0\nchr1\t3000\t+\tA\t0\n")
        scores = str(self.root / "scores.tsv")
        _, baseline = self.run_refanno(build_multiexon, "base", "--isoseq", "{root}/iso.bed12", "--splice-scores", scores)
        outdir, ablated = self.run_refanno(build_multiexon, "ablated", "--isoseq", "{root}/iso.bed12",
                                           "--splice-scores", scores, "--no-splice-scores")
        self.assertEqual(baseline["genes"], ablated["genes"])
        rows = self.read_tsv(outdir / "decision_report.tsv")
        primary = next(row for row in rows if row["role"] == "primary")
        self.assertNotIn("weak_splice_sites", primary["review"])
        self.assertEqual(primary["splice_min_score"], "")
        self.assertEqual(primary["splice_sites_supported"], "0")
        baseline_rows = self.read_tsv(self.root / "base_out" / "decision_report.tsv")
        baseline_primary = next(row for row in baseline_rows if row["role"] == "primary")
        self.assertIn("weak_splice_sites", baseline_primary["review"])
        self.assertEqual(ablated["review_genes"], baseline["review_genes"] - 1)

    def test_no_rna_gate_keeps_weak_single_exon(self):
        weak = functools.partial(build_single_exon, short_depth=15)
        _, gated = self.run_refanno(weak, "gated", "--miniprot-gff", "{root}/evidence.gff3")
        outdir, ablated = self.run_refanno(weak, "ablated", "--miniprot-gff", "{root}/evidence.gff3",
                                           "--no-rna-gate")
        self.assertEqual(gated["genes"], 3)
        self.assertEqual(ablated["genes"], 4)
        short = next(row for row in self.read_tsv(outdir / "decision_report.tsv")
                     if row["source_model"] == "setA|short.t1")
        self.assertEqual(short["selection"], "rna_structure_depth")
        gated_events = self.read_tsv(self.root / "gated_out" / "decision_events.tsv")
        short_event = next(row for row in gated_events if row["source_model"] == "setA|short.t1")
        self.assertEqual(short_event["outcome"], "dropped")
        self.assertEqual(short_event["reason"], "unique_no_evidence")
        self.assertTrue(json.loads((outdir / "run_manifest.json").read_text())["parameters"]["no_rna_gate"])

    def test_keep_locus_conflicts_retains_lower_ranked_structure(self):
        _, baseline = self.run_refanno(build_single_exon, "base", "--miniprot-gff", "{root}/long_protein.gff3")
        outdir, ablated = self.run_refanno(build_single_exon, "ablated", "--miniprot-gff", "{root}/long_protein.gff3",
                                           "--keep-locus-conflicts")
        self.assertEqual(baseline["genes"], 1)
        self.assertEqual(ablated["genes"], 2)
        sources = {row["source_model"] for row in self.read_tsv(outdir / "decision_report.tsv")}
        self.assertEqual(sources, {"setA|short.t1", "setB|long.t1"})
        self.assertNotIn("setB|long.t1", (outdir / "conflicting_models.gff3").read_text())
        self.assertIn("setB|long.t1", (self.root / "base_out" / "conflicting_models.gff3").read_text())

    def test_source_weight_ranking_and_uniform_weights(self):
        _, weighted = self.run_refanno(build_multiexon, "weighted", "--isoseq", "{root}/iso.bed12",
                                       "--set-weight", "setB=5", "--rank-by-source-weight")
        primary = next(row for row in self.read_tsv(self.root / "weighted_out" / "decision_report.tsv") if row["role"] == "primary")
        self.assertEqual(primary["source_model"], "setB|txsetB")
        _, uniform = self.run_refanno(build_multiexon, "uniform", "--isoseq", "{root}/iso.bed12",
                                      "--set-weight", "setB=5", "--rank-by-source-weight", "--uniform-source-weights")
        primary = next(row for row in self.read_tsv(self.root / "uniform_out" / "decision_report.tsv") if row["role"] == "primary")
        self.assertEqual(primary["source_model"], "setA|txsetA")
        self.assertEqual(weighted["genes"], uniform["genes"])


if __name__ == "__main__":
    unittest.main()
