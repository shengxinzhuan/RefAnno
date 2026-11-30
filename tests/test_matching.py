import unittest

from refanno.matching import assign_transcripts, match_annotation, transcript_status
from refanno.models import Model


def model(gene, cds, strand="+", chrom="chr1", set_name="pred", tx=None):
    item = Model(set_name, gene, tx or f"{gene}.1", chrom, strand)
    item.cds = list(cds)
    item.finish()
    return item


class GeneRelationTests(unittest.TestCase):
    def test_upstream_reference_gene_is_not_counted_as_merged(self):
        # R3 很长，把 R1 拉进 k-mer 窗口；旧实现会把上游的 R1 也算成"被覆盖"
        reference = [model("R1", [(1, 1000)], set_name="ref"), model("R2", [(3001, 4000)], set_name="ref"),
                      model("R3", [(1, 3500)], set_name="ref")]
        predicted = [model("P", [(1100, 3000)])]
        result = match_annotation(predicted, reference)
        self.assertEqual(result["gene"]["merges"], 0)
        by_gene = {row["gene_id"]: row for row in result["per_predicted_gene"]}
        self.assertEqual(by_gene["P"]["merged_reference_genes"], [])


class TranscriptStatusTests(unittest.TestCase):
    def test_multi_exon_exact_contained_and_mismatch(self):
        reference = model("R", [(1001, 2000), (3001, 4000), (5001, 6000)])
        self.assertEqual(transcript_status(model("P", [(1001, 2000), (3001, 4000), (5001, 6000)]), reference), "exact")
        self.assertEqual(transcript_status(model("P", [(1001, 2000), (3001, 4000)]), reference), "contained")
        self.assertEqual(transcript_status(model("P", [(1001, 2000), (3001, 4001), (5001, 6000)]), reference), "")
        self.assertEqual(transcript_status(model("P", [(1001, 2000), (3001, 4000), (5001, 6000)], strand="-"), reference), "")
        self.assertEqual(transcript_status(model("P", [(1001, 2000), (3001, 4000), (5001, 6000)], chrom="chr2"), reference), "")

    def test_single_exon_rules(self):
        reference = model("R", [(1001, 1100)])
        self.assertEqual(transcript_status(model("P", [(1001, 1100)]), reference), "exact")
        self.assertEqual(transcript_status(model("P", [(1021, 1120)]), reference), "exact")
        self.assertEqual(transcript_status(model("P", [(1051, 1150)]), reference), "")
        self.assertEqual(transcript_status(model("P", [(1001, 1100), (1201, 1300)]), reference), "")
        multi = model("R", [(1001, 2000), (3001, 4000)])
        self.assertEqual(transcript_status(model("P", [(1001, 2000)]), multi), "contained")
        self.assertEqual(transcript_status(model("P", [(1001, 4000)]), multi), "")
        self.assertEqual(transcript_status(multi, model("R", [(1001, 2000)])), "")


class MatchAnnotationTests(unittest.TestCase):
    def setUp(self):
        self.reference = [
            model("R1", [(1001, 2000), (3001, 4000)], set_name="ref"),
            model("R2", [(5001, 6000), (7001, 8000)], set_name="ref"),
            model("R3", [(10001, 11000)], set_name="ref"),
            model("R4", [(20001, 21000), (22001, 23000)], set_name="ref"),
        ]
        self.predicted = [
            model("P1", [(1001, 2000), (3001, 4000)]),
            model("P2", [(5001, 6000), (7001, 8000)]),
            model("P3", [(10001, 11000)]),
            model("P4", [(1001, 2000)]),
            model("M1", [(1001, 8000)]),
            model("S1", [(20001, 21000)]),
            model("S2", [(22001, 23000)]),
        ]

    def test_gene_transcript_exon_intron_metrics(self):
        result = match_annotation(self.predicted, self.reference)
        self.assertEqual(result["reference"], {"genes": 4, "transcripts": 4, "single_exon_genes": 1})
        self.assertEqual(result["predicted"], {"genes": 7, "transcripts": 7, "single_exon_genes": 5})
        gene = result["gene"]
        self.assertEqual((gene["tp"], gene["fp"], gene["fn"]), (4, 3, 0))
        self.assertEqual((gene["merges"], gene["splits"]), (1, 1))
        transcript = result["transcript"]
        self.assertEqual((transcript["tp"], transcript["fp"], transcript["fn"]), (4, 3, 0))
        self.assertEqual(transcript["contained"], 1)
        exon = result["exon"]
        self.assertEqual((exon["tp"], exon["n_predicted"], exon["n_reference"]), (7, 8, 7))
        intron = result["intron"]
        self.assertEqual((intron["tp"], intron["n_predicted"], intron["n_reference"]), (2, 2, 3))
        self.assertEqual(intron["recall"], 0.6667)
        by_gene = {row["gene_id"]: row for row in result["per_predicted_gene"]}
        self.assertEqual(by_gene["P1"]["status"], "exact")
        self.assertEqual(by_gene["P1"]["reference_transcripts"], ["R1.1"])
        self.assertEqual(by_gene["P4"]["status"], "unmatched")
        self.assertEqual(by_gene["M1"]["merged_reference_genes"], ["R1", "R2"])
        split = [row["gene_id"] for row in result["per_reference_gene"] if row["split_by_predicted_genes"]]
        self.assertEqual(split, ["R4"])
        self.assertEqual({row["status"] for row in result["per_reference_gene"]}, {"exact", "contained"})

    def test_reference_subset_restricts_denominators(self):
        result = match_annotation(self.predicted, self.reference, reference_gene_subset={"R3"})
        self.assertEqual(result["reference"]["genes"], 1)
        self.assertEqual(result["reference"]["transcripts"], 1)
        self.assertEqual(result["predicted"]["genes"], 1)
        self.assertEqual((result["gene"]["tp"], result["gene"]["fp"], result["gene"]["fn"]), (1, 0, 0))
        self.assertEqual(result["exon"], {"tp": 1, "fp": 0, "fn": 0, "n_predicted": 1, "n_reference": 1,
                                          "precision": 1.0, "recall": 1.0, "f1": 1.0})
        self.assertEqual(result["intron"]["n_reference"], 0)

    def test_greedy_assignment_is_one_to_one(self):
        reference = [model("R", [(1001, 2000), (3001, 4000)], set_name="ref")]
        predicted = [model("A", [(1001, 2000), (3001, 4000)]), model("B", [(1001, 2000), (3001, 4000)])]
        pairs = assign_transcripts(predicted, reference)
        self.assertEqual(len(pairs), 1)
        result = match_annotation(predicted, reference)
        self.assertEqual(result["transcript"]["precision"], 0.5)
        self.assertEqual(result["gene"]["tp"], 1)
        self.assertEqual(result["gene"]["fp"], 1)


if __name__ == "__main__":
    unittest.main()
