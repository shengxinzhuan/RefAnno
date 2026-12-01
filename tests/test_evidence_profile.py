import csv
import json
import subprocess
import tempfile
import unittest
from pathlib import Path

from refanno.models import Model, attrs
from refanno.output import FEATURE_METRICS, PROFILE_FIELDS, SOURCE_FIELDS, gene_biotype, is_partial
from tests.golden import scenario_command, run_scenario


class BiotypeTests(unittest.TestCase):
    def model(self, status):
        model = Model("setA", "gene", "tx", "chr1", "+", exons=[(1, 30)], cds=[(1, 30)])
        model.orf_status = status
        return model

    def test_biotype_rules(self):
        expected = {
            "internal_stop": "pseudogene", "frame_error": "pseudogene",
            "no_start_no_stop": "unknown", "complete": "protein_coding",
            "no_start": "protein_coding", "no_stop": "protein_coding",
        }
        for status, label in expected.items():
            self.assertEqual(gene_biotype(self.model(status)), label, status)

    def test_partial_rules(self):
        for status in ("no_start", "no_stop"):
            self.assertTrue(is_partial(self.model(status)), status)
        for status in ("complete", "internal_stop", "frame_error", "no_start_no_stop"):
            self.assertFalse(is_partial(self.model(status)), status)


class EvidenceProfileTests(unittest.TestCase):
    def run_scenario(self, name):
        temp = tempfile.TemporaryDirectory(prefix="refanno-profile-")
        self.addCleanup(temp.cleanup)
        outdir = run_scenario(Path(temp.name), name)
        with (outdir / "evidence_profile.tsv").open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            rows = list(reader)
        return outdir, reader.fieldnames, rows

    def test_profile_matches_decision_report(self):
        for name in ("multiexon", "single_exon"):
            with self.subTest(scenario=name):
                outdir, columns, rows = self.run_scenario(name)
                self.assertEqual(columns, PROFILE_FIELDS)
                with (outdir / "decision_report.tsv").open(newline="") as handle:
                    report = list(csv.DictReader(handle, delimiter="\t"))
                kept = [row["transcript_id"] for row in rows if row["decision_bucket"] != "dropped"]
                self.assertEqual(kept, [row["transcript_id"] for row in report])
                dropped_genes = sum(1 for line in (outdir / "dropped.gff3").read_text().splitlines()
                                    if not line.startswith("#") and line.split("\t")[2] == "gene")
                self.assertEqual(sum(row["decision_bucket"] == "dropped" for row in rows), dropped_genes)
                for row in rows:
                    self.assertRegex(row["locus_id"], r"^L\d{6}$")
                    self.assertIn(row["decision_bucket"], {"final", "weak", "dropped"})
                    self.assertIn(row["gene_biotype"], {"protein_coding", "pseudogene", "unknown"})
                    self.assertIn(row["partial"], {"true", "false"})
                    self.assertIn(row["pseudo"], {"true", "false"})
                    self.assertRegex(row["cds_min_depth"], r"^\d+$")
                    self.assertRegex(row["cds_low_depth_fraction"], r"^[01]\.\d{3}$")

    def test_feature_counts_consistent_with_summary(self):
        for name in ("multiexon", "single_exon"):
            with self.subTest(scenario=name):
                outdir, _, _ = self.run_scenario(name)
                with (outdir / "feature_counts.tsv").open(newline="") as handle:
                    counts = {row["metric"]: int(row["value"])
                              for row in csv.DictReader(handle, delimiter="\t")}
                self.assertEqual(list(counts), FEATURE_METRICS)
                summary = json.loads((outdir / "summary.json").read_text())
                self.assertEqual(counts["genes_total"], summary["genes"])
                self.assertEqual(counts["genes_final"], summary["final_genes"])
                self.assertEqual(counts["genes_weak"], summary["weak_genes"])
                self.assertEqual(counts["genes_tandem"], summary["tandem_genes"])
                self.assertEqual(counts["genes_duplicate"], summary["duplicate_genes"])
                self.assertEqual(counts["transcripts_total"], summary["transcripts"])
                self.assertEqual(counts["transcripts_alternative"], summary["alternative_transcripts"])
                self.assertLessEqual(counts["genes_complete_cds"], counts["genes_total"])
                self.assertLessEqual(counts["transcripts_partial"], counts["transcripts_total"])


class GffQualifierTests(unittest.TestCase):
    def run_with_flag(self, name):
        temp = tempfile.TemporaryDirectory(prefix="refanno-qualifiers-")
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        builder, command = scenario_command(root, name)
        builder(root)
        result = subprocess.run(command + ["--gff-qualifiers"], text=True, capture_output=True)
        if result.returncode != 0:
            raise RuntimeError(result.stdout + result.stderr)
        return root / "out"

    def test_qualifiers_present(self):
        outdir = self.run_with_flag("multiexon")
        gene_attributes = []
        for path in ("final.gff3", "weak.gff3"):
            for line in (outdir / path).read_text().splitlines():
                if line.startswith("#"):
                    continue
                fields = line.split("\t")
                if fields[2] == "gene":
                    gene_attributes.append(attrs(fields[8]))
        self.assertTrue(gene_attributes, "no gene rows written")
        for attributes in gene_attributes:
            self.assertIn("biotype", attributes)
            self.assertEqual(attributes["biotype"], attributes["gene_biotype"])
            self.assertIn("noncanonical_junctions", attributes)
            self.assertIn("min_junction_support", attributes)

    def test_default_gff_has_no_qualifiers(self):
        with tempfile.TemporaryDirectory(prefix="refanno-qualifiers-") as temp:
            outdir = run_scenario(Path(temp), "multiexon")
            for line in (outdir / "final.gff3").read_text().splitlines():
                if line.startswith("#"):
                    continue
                fields = line.split("\t")
                if fields[2] == "gene":
                    attributes = attrs(fields[8])
                    self.assertEqual(attributes["gene_biotype"], "protein_coding")
                    self.assertNotIn("biotype", attributes)


class EvidenceSourceTests(unittest.TestCase):
    def run_scenario(self, name):
        temp = tempfile.TemporaryDirectory(prefix="refanno-sources-")
        self.addCleanup(temp.cleanup)
        outdir = run_scenario(Path(temp.name), name)
        with (outdir / "evidence_sources.tsv").open(newline="") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            return outdir, reader.fieldnames, list(reader)

    def test_sources_cover_every_output_transcript(self):
        for name in ("multiexon", "single_exon"):
            with self.subTest(scenario=name):
                outdir, columns, rows = self.run_scenario(name)
                self.assertEqual(columns, SOURCE_FIELDS)
                with (outdir / "decision_report.tsv").open(newline="") as handle:
                    report_ids = {row["transcript_id"] for row in csv.DictReader(handle, delimiter="\t")}
                self.assertTrue(report_ids <= {row["transcript_id"] for row in rows})
                for row in rows:
                    self.assertIn(row["source_type"], {"gff", "bam", "isoseq", "protein", "splice"})
                    self.assertRegex(row["locus_id"], r"^L\d{6}$")
                gff_rows = [row for row in rows if row["source_type"] == "gff"]
                self.assertTrue(gff_rows)
                for row in gff_rows:
                    self.assertIn(row["source_name"], {"setA", "setB", "miniprot"})
                    self.assertRegex(row["precise_junctions"], r"^\d+$")

    def test_bam_and_isoseq_rows(self):
        outdir, _, rows = self.run_scenario("multiexon")
        bam_rows = [row for row in rows if row["source_type"] == "bam"]
        self.assertTrue(bam_rows)
        for row in bam_rows:
            self.assertEqual(row["source_name"], "rna.bam")
            self.assertRegex(row["precise_junctions"], r"^\d+$")
            self.assertIn(row["full_intron_support"], {"0", "1"})
        iso_rows = [row for row in rows if row["source_type"] == "isoseq"]
        self.assertTrue(iso_rows)
        for row in iso_rows:
            self.assertEqual(row["source_name"], "iso.bed12")
            self.assertGreaterEqual(int(row["molecules"]), 2)
            self.assertEqual(row["full_intron_support"], "1")


class JunctionSourceBitTests(unittest.TestCase):
    def test_bam_mask_tracks_sources(self):
        from refanno.evidence import SJIndex

        sj = SJIndex()
        sj.add("chr1", (100, 200), "+", unique=2, bam_index=0)
        sj.add("chr1", (100, 200), "+", unique=1, bam_index=1)
        sj.add("chr1", (300, 400), "+", unique=1, bam_index=1)
        model = Model("setA", "gene", "tx", "chr1", "+")
        self.assertEqual(sj.bam_mask(model, (100, 200)), 0b11)
        self.assertEqual(sj.bam_mask(model, (300, 400)), 0b10)
        self.assertEqual(sj.bam_mask(model, (500, 600)), 0)
        sj.add("chr1", (500, 600), "+", unique=1, bam_index=1)
        self.assertEqual(sj.bam_mask(model, (500, 600)), 0b10)


class BamIntronSupportTests(unittest.TestCase):
    def setUp(self):
        self.model = Model("setA", "gene", "tx", "chr1", "+",
                           exons=[(100, 199), (300, 399)], cds=[(100, 199), (300, 399)])

    def test_counts_and_support(self):
        from refanno.evidence import SJIndex
        from refanno.output import bam_intron_support

        sj = SJIndex()
        sj.add("chr1", (200, 299), "+", unique=5, bam_index=0)
        sj.add("chr1", (200, 299), "+", unique=1, bam_index=1)
        sj.add("chr1", (200, 299), "+", unique=2, bam_index=1)
        self.assertEqual(sj.bam_counts(self.model, (200, 299)), [5, 3])
        self.assertEqual(bam_intron_support(sj, self.model, 3), (2, 2))
        self.assertEqual(bam_intron_support(sj, self.model, 4), (1, 1))

    def test_missing_bam_counts_as_zero(self):
        from refanno.evidence import SJIndex
        from refanno.output import bam_intron_support

        sj = SJIndex()
        sj.add("chr1", (200, 299), "+", unique=4, bam_index=1)
        self.assertEqual(sj.bam_counts(self.model, (200, 299)), [0, 4])
        self.assertEqual(bam_intron_support(sj, self.model, 3), (1, 1))

    def test_partial_only(self):
        from refanno.evidence import SJIndex
        from refanno.output import bam_intron_support

        model = Model("setA", "gene", "tx", "chr1", "+",
                      exons=[(100, 199), (300, 399), (500, 599)],
                      cds=[(100, 199), (300, 399), (500, 599)])
        sj = SJIndex()
        sj.add("chr1", (200, 299), "+", unique=5, bam_index=0)
        self.assertEqual(bam_intron_support(sj, model, 3), (0, 1))

    def test_no_intron_or_no_bam(self):
        from refanno.evidence import SJIndex
        from refanno.output import bam_intron_support

        single = Model("setA", "gene", "tx", "chr1", "+", exons=[(1, 90)], cds=[(1, 90)])
        sj = SJIndex()
        self.assertEqual(bam_intron_support(sj, self.model, 3), (0, 0))
        self.assertEqual(bam_intron_support(sj, single, 3), (0, 0))


if __name__ == "__main__":
    unittest.main()
