import tempfile
import unittest
from pathlib import Path

from refanno.chimera import annotate_chimera, paralog_chimera_note, tandem_fusion_note
from refanno.evidence import ProteinIndex
from refanno.models import Model, ProteinHit


def model(name, blocks, chrom="chr1", strand="+", set_name="setA"):
    return Model(set_name, name, f"{name}.t1", chrom, strand, exons=list(blocks), cds=list(blocks))


def hit(name, target, blocks, identity=0.9, chrom="chr1", strand="+"):
    return ProteinHit(name, chrom, strand, blocks[0][0], blocks[-1][1], identity, target, 1, 100,
                      cds=list(blocks))


class TandemFusionTests(unittest.TestCase):
    def test_split_across_two_non_overlapping_copies(self):
        left_copy = model("left", [(100, 199), (300, 399)])
        right_copy = model("right", [(1000, 1099), (1200, 1299)])
        fusion = model("fusion", [(100, 199), (1200, 1299)])
        note = tandem_fusion_note(fusion, [left_copy, right_copy, fusion])
        self.assertTrue(note)
        self.assertIn("tandem split", note)

    def test_overlapping_copies_are_not_fusion(self):
        left_copy = model("left", [(100, 199), (300, 399)])
        other = model("other", [(150, 249), (300, 399)])
        fusion = model("fusion", [(100, 199), (300, 399)])
        self.assertEqual(tandem_fusion_note(fusion, [left_copy, other, fusion]), "")

    def test_single_copy_covering_both_halves_is_not_fusion(self):
        full = model("full", [(100, 199), (300, 399)])
        fusion = model("fusion", [(100, 199), (300, 399)])
        self.assertEqual(tandem_fusion_note(fusion, [full, fusion]), "")


class ParalogChimeraTests(unittest.TestCase):
    def test_split_across_two_protein_targets(self):
        chimera = model("chimera", [(100, 199), (300, 399)])
        hits = [hit("h1", "P1", [(100, 199)]), hit("h2", "P2", [(300, 399)])]
        note = paralog_chimera_note(chimera, hits)
        self.assertTrue(note)
        self.assertIn("protein split", note)
        self.assertIn("P1", note)
        self.assertIn("P2", note)

    def test_two_full_length_homologs_are_not_chimera(self):
        chimera = model("gene", [(100, 199), (300, 399)])
        hits = [hit("h1", "P1", [(100, 199), (300, 399)]),
                hit("h2", "P2", [(100, 199), (300, 399)])]
        self.assertEqual(paralog_chimera_note(chimera, hits), "")

    def test_same_target_hits_twice(self):
        chimera = model("gene", [(100, 199), (300, 399)])
        hits = [hit("h1", "P1", [(100, 199)]), hit("h2", "P1", [(300, 399)])]
        note = paralog_chimera_note(chimera, hits)
        self.assertIn("P1", note)


class ProteinOverlapTests(unittest.TestCase):
    def test_overlapping_hits_respect_identity_and_strand(self):
        text = "\n".join([
            "##gff-version 3",
            "chr1\tminiprot\tmRNA\t100\t199\t.\t+\t.\tID=h1;Target=P1 1 100;Identity=0.9",
            "chr1\tminiprot\tCDS\t100\t199\t.\t+\t0\tParent=h1",
            "chr1\tminiprot\tmRNA\t300\t399\t.\t+\t.\tID=h2;Target=P2 1 100;Identity=0.8",
            "chr1\tminiprot\tCDS\t300\t399\t.\t+\t0\tParent=h2",
            "chr1\tminiprot\tmRNA\t500\t599\t.\t-\t.\tID=h3;Target=P3 1 100;Identity=0.9",
            "chr1\tminiprot\tCDS\t500\t599\t.\t-\t0\tParent=h3",
        ])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "hits.gff3"
            path.write_text(text)
            index = ProteinIndex(str(path))
        target = model("gene", [(100, 199), (300, 399)])
        self.assertEqual({h.target for h in index.overlapping_hits(target, 0.85)}, {"P1"})
        self.assertEqual({h.target for h in index.overlapping_hits(target)}, {"P1", "P2"})


class AnnotateTests(unittest.TestCase):
    def test_annotate_sets_both_flags(self):
        class Args:
            tandem_cds_ratio = 1.8
            tandem_max_gap = 20000
            min_protein_identity = 0.3

        fusion = model("fusion", [(100, 199), (1200, 1299)])
        left_copy = model("left", [(100, 199), (300, 399)])
        right_copy = model("right", [(1000, 1099), (1200, 1299)])
        chimera = model("chimera", [(5000, 5099), (5200, 5299)])
        hits_text = "\n".join([
            "##gff-version 3",
            "chr1\tminiprot\tmRNA\t5000\t5099\t.\t+\t.\tID=h1;Target=P1 1 50;Identity=0.9",
            "chr1\tminiprot\tCDS\t5000\t5099\t.\t+\t0\tParent=h1",
            "chr1\tminiprot\tmRNA\t5200\t5299\t.\t+\t.\tID=h2;Target=P2 1 50;Identity=0.9",
            "chr1\tminiprot\tCDS\t5200\t5299\t.\t+\t0\tParent=h2",
        ])
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp) / "hits.gff3"
            path.write_text(hits_text)
            proteins = ProteinIndex(str(path))
        models = [fusion, left_copy, right_copy, chimera]
        annotate_chimera(models, proteins, Args())
        self.assertTrue(fusion.fusion_candidate)
        self.assertFalse(fusion.chimera_candidate)
        self.assertTrue(chimera.chimera_candidate)
        self.assertFalse(chimera.fusion_candidate)
        self.assertTrue(fusion.chimera_note)
        self.assertTrue(chimera.chimera_note)


if __name__ == "__main__":
    unittest.main()
