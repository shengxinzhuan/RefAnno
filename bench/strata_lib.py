"""分层库：给参考基因打上"难度"标签，供 bench/40_metrics.py 做分层指标。

标签：表达量（unique CDS 深度）、Iso-seq 支持、输入集合一致数、是否处于串联/重复簇、是否可检验。
"""
import csv
import os
from argparse import Namespace
from collections import defaultdict

from refanno.adjudication import detect_duplicate_clusters
from refanno.evidence import DepthIndex, Genome, IsoIndex, SJIndex, load_bam_junctions, load_bed12, load_iso_bam, parse_gff
from refanno.matching import assign_transcripts

DEPTH_EDGES = [("0", -1e-9, 1e-9), ("(0,5]", 1e-9, 5), ("(5,20]", 5, 20), (">20", 20, float("inf"))]
FIELDS = ["gene_id", "chrom", "strand", "start", "end", "n_transcripts", "cds_depth", "isoseq_support",
          "agreement", "tandem", "expressed", "depth_bin"]
TANDEM_DEFAULTS = Namespace(tandem_max_gap=20000, tandem_cds_ratio=1.8, conflict_overlap=0.3, tandem_min_members=3)


def depth_bin(value):
    for label, low, high in DEPTH_EDGES:
        if low < value <= high:
            return label
    return ">20"


def build_strata(reference_gff, input_gffs, genome_path, bam_paths=(), iso_paths=(), min_coverage=0.9):
    genome = Genome(genome_path)
    reference = parse_gff(reference_gff, "reference")
    genes = defaultdict(list)
    for model in reference:
        genes[model.gene_id].append(model)
    depth_values = {model.key: 0.0 for model in reference}
    if bam_paths:
        depth = DepthIndex(list(bam_paths), reference)
        load_bam_junctions(list(bam_paths), genome, SJIndex(), depth)
        depth_values = {model.key: depth.get(model)[1] for model in reference}
    iso_values = {model.key: 0 for model in reference}
    if iso_paths:
        chains = []
        for path in iso_paths:
            chains.extend(load_iso_bam(path, genome) if path.lower().endswith((".bam", ".cram")) else load_bed12(path))
        iso = IsoIndex(chains)
        iso_values = {model.key: iso.exact_support(model, min_coverage) for model in reference}
    agreement = defaultdict(set)
    for name, path in (input_gffs or {}).items():
        matched = {other.gene_id for _, other, _ in assign_transcripts(parse_gff(path, name), reference)}
        for gene in matched:
            agreement[gene].add(name)
    annotations = detect_duplicate_clusters(reference, TANDEM_DEFAULTS)
    tandem_genes = {model.gene_id for model in reference if model.key in annotations}
    rows = []
    for gene, items in sorted(genes.items(), key=lambda pair: (pair[1][0].chrom, pair[1][0].cds[0][0], pair[0])):
        depth_value = max(depth_values[m.key] for m in items)
        iso_value = max(iso_values[m.key] for m in items)
        rows.append({
            "gene_id": gene, "chrom": items[0].chrom, "strand": items[0].strand,
            "start": min(m.cds[0][0] for m in items), "end": max(m.cds[-1][1] for m in items),
            "n_transcripts": len(items), "cds_depth": f"{depth_value:.2f}", "isoseq_support": iso_value,
            "agreement": len(agreement.get(gene, ())), "tandem": int(gene in tandem_genes),
            "expressed": int(depth_value > 0 or iso_value > 0), "depth_bin": depth_bin(depth_value),
        })
    return rows


def load_strata(path):
    """读取 strata.tsv → {列名: {gene_id: 值}}，跳过坐标类列。"""
    skip = {"gene_id", "chrom", "strand", "start", "end", "n_transcripts", "cds_depth", "isoseq_support"}
    values = defaultdict(dict)
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for key, value in row.items():
                if key not in skip:
                    values[key][row["gene_id"]] = value
    return dict(values)


def write_strata(path, rows):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
