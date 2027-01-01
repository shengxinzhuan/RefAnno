from collections import defaultdict

from .adjudication import model_rank, reciprocal_cds_overlap
import bisect
from .models import blocks_coverage, translate


def consensus_exons(reads, node_window=3, end_window=50):
    clusters = []
    for read in sorted(reads, key=lambda r: (len(r.exons), r.exons, r.read_id)):
        for cluster in clusters:
            reference = cluster[0]
            if len(reference.exons) != len(read.exons):
                continue
            compatible = True
            for i, (left, right) in enumerate(zip(reference.exons, read.exons)):
                start_window = end_window if i == 0 else node_window
                stop_window = end_window if i == len(read.exons) - 1 else node_window
                if abs(left[0] - right[0]) > start_window or abs(left[1] - right[1]) > stop_window:
                    compatible = False
                    break
            if compatible:
                cluster.append(read)
                break
        else:
            clusters.append([read])
    if not clusters:
        return None, 0, 0.0, []
    best = max(clusters, key=lambda c: (len(c), -c[0].start, c[0].read_id))
    n = len(best[0].exons)
    medians = []
    for i in range(n):
        medians.append((sorted(r.exons[i][0] for r in best)[len(best) // 2],
                        sorted(r.exons[i][1] for r in best)[len(best) // 2]))
    medoid = min(best, key=lambda r: (sum(abs(r.exons[i][0] - medians[i][0]) +
                                             abs(r.exons[i][1] - medians[i][1]) for i in range(n)), r.read_id))
    return medoid, len(best), len(best) / len(reads), best


def apply_utr_consensus(winners, iso, args):
    for winner in winners:
        model = winner["model"]
        reads = iso.utr_compatible(model, args.min_cds_coverage)
        if len(reads) < args.utr_min_molecules:
            continue
        best, support, dominance, members = consensus_exons(reads)
        if support < args.utr_min_molecules or dominance < args.utr_dominance:
            model.review.append("utr_consensus_ambiguous")
            continue
        if blocks_coverage(best.exons, model.cds) != model.cds_len:
            model.review.append("utr_consensus_incomplete")
            continue
        old = list(model.exons)
        model.exons = sorted(best.exons)
        model.utr_note = f"{best.read_id}:n={support}:frac={dominance:.2f}"
        winner["utr_changed"] = old != model.exons
        if winner["utr_changed"]:
            winner["change"] = {
                "type": "UTR_consensus", "old_exons": old, "new_exons": list(model.exons),
                "molecules": [read.read_id for read in members], "support": support,
                "dominance": dominance,
            }


def valid_alternative(model, sj, iso, genome, args):
    if not model.cds or not model.exons or model.cds_len % 3:
        return False
    if blocks_coverage(model.exons, model.cds) != model.cds_len:
        return False
    protein = translate(genome.cds_sequence(model))
    if "*" in protein[:-1]:
        return False
    for intron in model.cds_introns:
        if not 5 <= intron[1] - intron[0] + 1 <= 200000:
            return False
        motif = genome.splice_strand(model.chrom, [intron])
        unique, _ = sj.get(model, intron)
        if motif != model.strand and unique < args.min_sj and iso.junction_support(model, intron) < args.min_isoform_molecules:
            return False
    return True


def _build_winner_cds_index(winners):
    """Spatial index of retained primary models' CDS by (chrom, strand) for fast overlap lookup."""
    by_cs = defaultdict(list)
    for w in winners:
        m = w["model"]
        if m.cds:
            by_cs[(m.chrom, m.strand)].append(m)
    idx = {}
    for key, models in by_cs.items():
        models.sort(key=lambda m: (m.cds[0][0], m.cds[-1][1], m.key))
        starts = [m.cds[0][0] for m in models]
        max_span = max(m.cds[-1][1] - m.cds[0][0] + 1 for m in models)
        idx[key] = (starts, max_span, models)
    return idx


def _conflicts_with_other_winner_cds(model, self_primary, winner_cds_index, overlap_limit):
    """Return True if model conflicts with the primary model of a different retained locus."""
    entry = winner_cds_index.get((model.chrom, model.strand))
    if not entry or not model.cds:
        return False
    starts, max_span, items = entry
    cs, ce = model.cds[0][0], model.cds[-1][1]
    lo = bisect.bisect_left(starts, cs - max_span)
    hi = bisect.bisect_right(starts, ce)
    for i in range(lo, hi):
        other = items[i]
        if other.key == self_primary.key or other.cds[-1][1] < cs:
            continue
        if max(reciprocal_cds_overlap(model, other)) > overlap_limit:
            return True
    return False


def attach_isoforms(winners, sj, iso, genome, args):
    primary_keys = {w["model"].key for w in winners}
    winner_cds_index = _build_winner_cds_index(winners)
    allow_cross = getattr(args, "allow_cross_locus_isoforms", False)
    overlap_limit = getattr(args, "conflict_overlap", 0.3)
    for winner in winners:
        primary = winner["model"]
        candidates = []
        for model in winner["locus"]:
            if model.key in primary_keys or model is primary or model.strand != primary.strand:
                continue
            if not allow_cross and _conflicts_with_other_winner_cds(model, primary, winner_cds_index, overlap_limit):
                continue
            if model.cds_introns == primary.cds_introns:
                continue
            support = iso.exact_support(model, args.min_cds_coverage)
            if support < args.min_isoform_molecules:
                continue
            if not valid_alternative(model, sj, iso, genome, args):
                continue
            candidates.append((support, model))
        candidates.sort(key=lambda item: (-item[0],) + model_rank(item[1]))
        seen_chains = {primary.cds_introns}
        for support, model in candidates:
            if len(winner["alternatives"]) >= args.max_isoforms - 1:
                break
            if model.cds_introns in seen_chains:
                continue
            seen_chains.add(model.cds_introns)
            winner["alternatives"].append((model, support))


def reattachable(model, args):
    """冲突落选模型能否补挂为获胜基因的备选转录本。

    只考虑多外显子模型：单外显子落选的边界证据太弱，且单外显子参考的匹配
    规则不同，补挂收益不抵假阳性风险。证据要求二选一：全部 CDS junction
    有 RNA 支持，或有独立蛋白支持。
    """
    if not model.junctions_total:
        return False
    if not model.complete_cds or model.cds_len < args.reattach_min_cds:
        return False
    return model.junctions_supported == model.junctions_total or model.protein_supported


def reattach_conflicts(winners, relations, sj, iso, genome, args):
    """把同座位冲突中落选但证据达标的多外显子结构补挂为获胜基因的备选转录本。

    裁决阶段每条链只保留排名最高的代表，其余链整组淘汰；其中相当一部分是
    真实存在的可变剪接链。这里按 locus_conflict 关系找回落选链，证据门控
    合格后挂到获胜基因下，不新增基因、不改变主代表。
    """
    models_by_key = {}
    for winner in winners:
        for model in winner["locus"]:
            models_by_key[model.key] = model
    losers = defaultdict(list)
    for key, relation in relations.items():
        if relation.get("rule") == "locus_conflict":
            losers[relation.get("related_model", "")].append(key)
    winner_cds_index = _build_winner_cds_index(winners)
    allow_cross = getattr(args, "allow_cross_locus_isoforms", False)
    overlap_limit = getattr(args, "conflict_overlap", 0.3)
    for winner in winners:
        primary = winner["model"]
        keys = losers.get(primary.key)
        if not keys:
            continue
        attached = {primary.key} | {model.key for model, _ in winner["alternatives"]}
        chains = {primary.cds_introns} | {model.cds_introns for model, _ in winner["alternatives"]}
        candidates = []
        for key in keys:
            model = models_by_key.get(key)
            if model is None or model.key in attached or model.cds_introns in chains:
                continue
            if not reattachable(model, args):
                continue
            if not allow_cross and _conflicts_with_other_winner_cds(model, primary, winner_cds_index, overlap_limit):
                continue
            if not valid_alternative(model, sj, iso, genome, args):
                continue
            candidates.append(model)
        candidates.sort(key=model_rank)
        reattached = 0
        for model in candidates:
            if len(winner["alternatives"]) >= args.max_isoforms - 1:
                break
            if reattached >= args.reattach_max_per_gene:
                break
            if model.cds_introns in chains:
                continue
            chains.add(model.cds_introns)
            model.conflict_reattach = True
            winner["alternatives"].append((model, model.iso_support))
            reattached += 1
