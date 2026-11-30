"""预测注释对参考注释的匹配与指标，供 calibrate 子命令和 bench 评测共用。

转录本匹配只看剪接链：多外显子要求 CDS 内含子链完全相同（exact），
或预测链是参考链的子集（contained）；单外显子按 CDS 互覆比例。
基因级、外显子级、内含子级指标都建立在这个匹配之上。
"""
import bisect
from collections import defaultdict

from .models import blocks_coverage, natural_key, overlap

SINGLE_EXON_OVERLAP = 0.8
GENE_COVERED_FRACTION = 0.5


def merge_blocks(blocks):
    merged = []
    for start, end in sorted(blocks):
        if merged and start <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], end)
        else:
            merged.append([start, end])
    return [(start, end) for start, end in merged]


def blocks_len(blocks):
    return sum(end - start + 1 for start, end in blocks)


def blocks_cover(source, target):
    return blocks_coverage(source, target) >= GENE_COVERED_FRACTION * max(blocks_len(target), 1)


def cds_overlap_fraction(source, target):
    return blocks_coverage(source.cds, target.cds) / max(target.cds_len, 1)


def transcript_status(predicted, reference, single_exon_overlap=SINGLE_EXON_OVERLAP):
    if predicted.chrom != reference.chrom or predicted.strand != reference.strand:
        return ""
    predicted_introns, reference_introns = predicted.cds_introns, reference.cds_introns
    if predicted_introns and reference_introns:
        if predicted_introns == reference_introns:
            return "exact"
        if set(predicted_introns) < set(reference_introns):
            return "contained"
        return ""
    if not predicted_introns and not reference_introns:
        shared = overlap(predicted.cds[0], reference.cds[0])
        if shared and shared / predicted.cds_len >= single_exon_overlap and shared / reference.cds_len >= single_exon_overlap:
            return "exact"
        return ""
    single, multi = (predicted, reference) if not predicted_introns else (reference, predicted)
    if blocks_coverage(multi.cds, single.cds) >= single_exon_overlap * single.cds_len:
        return "contained" if not predicted_introns else ""
    return ""


def _prf(tp, predicted, reference):
    precision = tp / predicted if predicted else 0.0
    recall = tp / reference if reference else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {"tp": tp, "fp": predicted - tp, "fn": reference - tp, "n_predicted": predicted, "n_reference": reference,
            "precision": round(precision, 4), "recall": round(recall, 4), "f1": round(f1, 4)}


def _level_counts(predicted_items, reference_items):
    predicted_set, reference_set = set(predicted_items), set(reference_items)
    return _prf(len(predicted_set & reference_set), len(predicted_set), len(reference_set))


def group_by_gene(models):
    genes = defaultdict(list)
    for model in models:
        genes[model.gene_id].append(model)
    return genes


def locus_index(models):
    """按 (chrom, strand) 建索引：(起点数组, 最大跨度, 按 CDS 起点排序的模型)。"""
    by_locus = defaultdict(list)
    for model in models:
        by_locus[(model.chrom, model.strand)].append(model)
    indexes = {}
    for key, items in by_locus.items():
        items.sort(key=lambda m: (m.cds[0][0], m.cds[-1][1], m.key))
        indexes[key] = ([m.cds[0][0] for m in items], max(m.cds[-1][1] - m.cds[0][0] + 1 for m in items), items)
    return indexes


def assign_transcripts(predicted, reference, index=None, single_exon_overlap=SINGLE_EXON_OVERLAP):
    """贪心一对一分配：exact 优先，其次 CDS 互覆更高；每条预测/参考转录本最多匹配一次。"""
    index = index if index is not None else locus_index(reference)
    candidates = []
    for model in predicted:
        entry = index.get((model.chrom, model.strand))
        if entry is None:
            continue
        starts, max_span, items = entry
        lo = bisect.bisect_left(starts, model.cds[0][0] - max_span)
        hi = bisect.bisect_right(starts, model.cds[-1][1])
        for other in items[lo:hi]:
            if other.cds[-1][1] < model.cds[0][0]:
                continue
            status = transcript_status(model, other, single_exon_overlap)
            if status:
                candidates.append((status != "exact", -min(cds_overlap_fraction(model, other), cds_overlap_fraction(other, model)),
                                   model.key, other.key, model, other, status))
    candidates.sort()
    taken_predicted, taken_reference = set(), set()
    pairs = []
    for _, _, _, _, model, other, status in candidates:
        if model.key in taken_predicted or other.key in taken_reference:
            continue
        taken_predicted.add(model.key)
        taken_reference.add(other.key)
        pairs.append((model, other, status))
    return pairs


def gene_relations(predicted_genes, reference_genes):
    """基因级覆盖关系：预测基因 CDS 覆盖参考基因 CDS ≥50% 记为覆盖；统计合并与拆分。"""
    predicted_blocks = {gene: merge_blocks([block for m in items for block in m.cds])
                        for gene, items in predicted_genes.items()}
    reference_blocks = {gene: merge_blocks([block for m in items for block in m.cds])
                        for gene, items in reference_genes.items()}
    spans = defaultdict(list)
    for gene, blocks in reference_blocks.items():
        chrom, strand = reference_genes[gene][0].chrom, reference_genes[gene][0].strand
        spans[(chrom, strand)].append((blocks[0][0], blocks[-1][1], gene))
    indexes = {}
    for key, items in spans.items():
        items.sort()
        indexes[key] = ([item[0] for item in items], max(item[1] - item[0] + 1 for item in items), items)
    covered_by = defaultdict(list)
    for gene, blocks in predicted_blocks.items():
        chrom, strand = predicted_genes[gene][0].chrom, predicted_genes[gene][0].strand
        entry = indexes.get((chrom, strand))
        if entry is None:
            continue
        starts, max_span, items = entry
        lo = bisect.bisect_left(starts, blocks[0][0] - max_span)
        hi = bisect.bisect_right(starts, blocks[-1][1])
        for start, end, ref_gene in items[lo:hi]:
            if end < blocks[0][0]:
                continue
            if blocks_cover(blocks, reference_blocks[ref_gene]):
                covered_by[gene].append(ref_gene)
    covering = defaultdict(list)
    for gene, ref_genes in covered_by.items():
        for ref_gene in ref_genes:
            covering[ref_gene].append(gene)
    merges = sum(len(ref_genes) >= 2 for ref_genes in covered_by.values())
    return covered_by, covering, merges


def match_annotation(predicted, reference, reference_gene_subset=None, single_exon_overlap=SINGLE_EXON_OVERLAP):
    in_subset = lambda gene: reference_gene_subset is None or gene in reference_gene_subset
    pairs = assign_transcripts(predicted, reference, single_exon_overlap=single_exon_overlap)
    predicted_pairs = {model.key: (other, status) for model, other, status in pairs}
    reference_pairs = {other.key: (model, status) for model, other, status in pairs}
    predicted_genes, reference_genes = group_by_gene(predicted), group_by_gene(reference)
    covered_by, covering, merges = gene_relations(predicted_genes, reference_genes)
    exact_reference = {other.gene_id for _, other, status in pairs if status == "exact"}

    def split_genes(ref_gene):
        genes = sorted(covering.get(ref_gene, []))
        return genes if len(genes) >= 2 and ref_gene not in exact_reference else []

    splits = sum(bool(split_genes(gene)) for gene in reference_genes)

    per_predicted_gene = []
    for gene, items in sorted(predicted_genes.items(),
                              key=lambda pair: (natural_key(pair[1][0].chrom), pair[1][0].cds[0][0], pair[0])):
        statuses = [predicted_pairs[m.key][1] for m in items if m.key in predicted_pairs]
        hits = [predicted_pairs[m.key][0] for m in items if m.key in predicted_pairs]
        merged = sorted(covered_by.get(gene, []))
        per_predicted_gene.append({
            "gene_id": gene, "chrom": items[0].chrom, "strand": items[0].strand,
            "start": min(m.cds[0][0] for m in items), "end": max(m.cds[-1][1] for m in items),
            "n_transcripts": len(items),
            "status": "exact" if "exact" in statuses else "contained" if statuses else "unmatched",
            "reference_genes": sorted({hit.gene_id for hit in hits}),
            "reference_transcripts": sorted({hit.tx_id for hit in hits}),
            "merged_reference_genes": merged if len(merged) >= 2 else [],
        })
    per_reference_gene = []
    for gene, items in sorted(reference_genes.items(),
                              key=lambda pair: (natural_key(pair[1][0].chrom), pair[1][0].cds[0][0], pair[0])):
        statuses = [reference_pairs[m.key][1] for m in items if m.key in reference_pairs]
        per_reference_gene.append({
            "gene_id": gene, "chrom": items[0].chrom, "strand": items[0].strand,
            "start": min(m.cds[0][0] for m in items), "end": max(m.cds[-1][1] for m in items),
            "n_transcripts": len(items),
            "status": "exact" if "exact" in statuses else "contained" if statuses else "unmatched",
            "split_by_predicted_genes": split_genes(gene),
        })
    counted_reference = [row for row in per_reference_gene if in_subset(row["gene_id"])]
    subset_reference_models = [m for m in reference if in_subset(m.gene_id)]
    if reference_gene_subset is None:
        region_genes = set(predicted_genes)
    else:
        subset_blocks = [(items[0].chrom, merge_blocks([block for m in items for block in m.cds]))
                         for gene, items in reference_genes.items() if in_subset(gene)]
        region_genes = set()
        for gene, items in predicted_genes.items():
            blocks = merge_blocks([block for m in items for block in m.cds])
            chrom = items[0].chrom
            if any(chrom == other_chrom and blocks_coverage(blocks, other) for other_chrom, other in subset_blocks):
                region_genes.add(gene)
    region_models = [m for m in predicted if m.gene_id in region_genes]
    gene_tp = sum(row["status"] != "unmatched" and row["gene_id"] in region_genes for row in per_predicted_gene)
    gene_fn = sum(row["status"] == "unmatched" for row in counted_reference)
    pairs_in_region = [(model, other, status) for model, other, status in pairs
                       if model.gene_id in region_genes and in_subset(other.gene_id)]
    return {
        "reference": {"genes": len(counted_reference), "transcripts": len(subset_reference_models),
                      "single_exon_genes": sum(not m.cds_introns for gene, items in reference_genes.items()
                                               if in_subset(gene) for m in items)},
        "predicted": {"genes": len(region_genes), "transcripts": len(region_models),
                      "single_exon_genes": sum(not m.cds_introns for m in region_models)},
        "gene": {**_prf(gene_tp, len(region_genes), len(counted_reference)), "merges": merges, "splits": splits},
        "transcript": {**_prf(len(pairs_in_region), len(region_models), len(subset_reference_models)),
                       "contained": sum(status == "contained" for _, _, status in pairs_in_region)},
        "exon": _level_counts([(m.chrom, s, e, m.strand) for m in region_models for s, e in m.exons],
                              [(m.chrom, s, e, m.strand) for m in subset_reference_models for s, e in m.exons]),
        "intron": _level_counts([(m.chrom, s, e, m.strand) for m in region_models for s, e in m.cds_introns],
                                [(m.chrom, s, e, m.strand) for m in subset_reference_models for s, e in m.cds_introns]),
        "per_predicted_gene": per_predicted_gene,
        "per_reference_gene": per_reference_gene,
    }
