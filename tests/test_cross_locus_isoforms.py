import unittest
from types import SimpleNamespace

from refanno.consensus import attach_isoforms, reattach_conflicts
from refanno.models import Model


class _FakeGenome:
    def cds_sequence(self, model):
        return "ATGGCT" * 120

    def splice_strand(self, chrom, introns):
        return "+"


class _FakeSJ:
    def get(self, model, intron):
        return 10, 10


class _FakeIso:
    def exact_support(self, model, cov):
        return 5

    def junction_support(self, model, intron):
        return 0


def _mk_model(gene_id, tx_id, cds):
    m = Model("setA", gene_id, tx_id, "chr1", "+", exons=list(cds), cds=list(cds))
    m.complete_cds = True
    m.junctions_supported = len(m.cds_introns)
    m.protein_supported = False
    m.iso_support = 5
    return m


def _args(allow_cross=False):
    return SimpleNamespace(
        min_cds_coverage=0.9, min_isoform_molecules=2, max_isoforms=3,
        reattach_min_cds=150, reattach_max_per_gene=2, min_sj=3,
        conflict_overlap=0.3, allow_cross_locus_isoforms=allow_cross,
    )


def _fixtures():
    # Primary A at 1000-1339; primary B (other winner) at 2200-2539 -> A and B do not conflict
    prim_a = _mk_model("gA", "txA", [(1000, 1119), (1220, 1339)])
    prim_b = _mk_model("gB", "txB", [(2200, 2319), (2420, 2539)])
    # Genuine same-locus alternative of A: small CDS end differences, no overlap with B
    alt_a = _mk_model("gA", "txA_alt", [(1000, 1119), (1250, 1366)])
    # Cross-locus chimeric candidate assigned to A's locus: overlaps B's primary CDS (>0.4 reciprocal) and differs in chain from A
    cross = _mk_model("gA", "txCross", [(1220, 1339), (2220, 2351)])
    w_a = {"model": prim_a, "locus": [prim_a, alt_a, cross], "alternatives": []}
    w_b = {"model": prim_b, "locus": [prim_b], "alternatives": []}
    return prim_a, cross, alt_a, w_a, w_b


class CrossLocusIsoformGuardTests(unittest.TestCase):
    def test_attach_isoforms_rejects_cross_locus_model_by_default(self):
        _, cross, alt_a, w_a, w_b = _fixtures()
        attach_isoforms([w_a, w_b], _FakeSJ(), _FakeIso(), _FakeGenome(), _args(False))
        tx_ids = [m.tx_id for m, _ in w_a["alternatives"]]
        self.assertIn("txA_alt", tx_ids)
        self.assertNotIn("txCross", tx_ids)

    def test_attach_isoforms_allow_cross_flag_restores_legacy(self):
        _, cross, _, w_a, w_b = _fixtures()
        attach_isoforms([w_a, w_b], _FakeSJ(), _FakeIso(), _FakeGenome(), _args(True))
        tx_ids = [m.tx_id for m, _ in w_a["alternatives"]]
        self.assertIn("txCross", tx_ids)

    def test_reattach_conflicts_skips_model_conflicting_with_other_winner(self):
        prim_a, cross, _, w_a, w_b = _fixtures()
        relations = {cross.key: {"rule": "locus_conflict", "related_model": prim_a.key}}
        reattach_conflicts([w_a, w_b], relations, _FakeSJ(), _FakeIso(), _FakeGenome(), _args(False))
        self.assertEqual(w_a["alternatives"], [])
        reattach_conflicts([w_a, w_b], relations, _FakeSJ(), _FakeIso(), _FakeGenome(), _args(True))
        self.assertEqual([m.tx_id for m, _ in w_a["alternatives"]], ["txCross"])


if __name__ == "__main__":
    unittest.main()
