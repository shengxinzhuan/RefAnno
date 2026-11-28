"""refanno validate：用 Iso-seq 与二代 BAM 独立检验任意 GFF3 的转录结构。

不看来源、不看软件，只回答一个问题：这条转录本的剪接链有没有被转录证据支持。
用于留出验证（RefAnno 不看 Iso-seq 跑一遍，再用 Iso-seq 检验），也可直接套在竞品输出上。
"""
import argparse
import csv
import json
import os
import sys
from collections import Counter, defaultdict

from .audit import write_json
from .evidence import (
    DepthIndex,
    Genome,
    IsoIndex,
    SJIndex,
    load_bam_junctions,
    load_bed12,
    load_iso_bam,
    parse_gff,
)
from .models import TX_TYPES, natural_key

FIELDS = ["gene_id", "transcript_id", "tier", "source_model", "chrom", "strand", "start", "end", "n_introns",
          "isoseq_locus_reads", "isoseq_exact", "isoseq_junctions", "short_read_junctions",
          "junctions_supported", "junctions_total", "cds_depth", "cds_coverage", "verdict",
          "evidence_class", "reason", "selection"]
VERDICTS = ["exact", "partial", "depth_only", "none", "untestable"]


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="refanno validate",
        description="用 Iso-seq 与二代 BAM 独立检验 GFF3 中每条转录本的剪接结构（不需要参考注释）")
    parser.add_argument("--gff", required=True, help="待检验 GFF3（含 CDS），tier 记为 final")
    parser.add_argument("--weak-gff", help="可选，弱支持层 GFF3，tier 记为 weak")
    parser.add_argument("--dropped-gff", help="可选，被淘汰模型 GFF3，tier 记为 dropped")
    parser.add_argument("--genome", required=True, help="基因组 FASTA")
    parser.add_argument("--isoseq", action="append", default=[], help="Iso-seq BAM 或 BED12，可多次")
    parser.add_argument("--bam", action="append", default=[], help="二代坐标排序 BAM，可多次")
    parser.add_argument("--min-molecules", type=int, default=2, help="精确链或 junction 支持所需 Iso-seq 分子数")
    parser.add_argument("--min-coverage", type=float, default=0.9, help="精确链所需 CDS 覆盖")
    parser.add_argument("--min-sj", type=int, default=3, help="junction 支持所需二代 unique reads")
    parser.add_argument("--decision-report", help="可选 RefAnno decision_report.tsv，按 transcript_id 连接证据等级")
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args(argv)
    if not args.isoseq and not args.bam:
        parser.error("至少需要一种证据：--isoseq 或 --bam")
    if args.min_molecules < 1 or args.min_sj < 1:
        parser.error("分子数和 reads 阈值必须至少为 1")
    if not 0 < args.min_coverage <= 1:
        parser.error("--min-coverage 必须在 (0, 1] 之间")
    return args


def load_iso_chains(paths, genome):
    chains = []
    for path in paths:
        if path.lower().endswith((".bam", ".cram")):
            chains.extend(load_iso_bam(path, genome))
        else:
            chains.extend(load_bed12(path))
    return chains


def count_transcripts(path):
    total = 0
    with open(path) as handle:
        for line in handle:
            fields = line.split("\t")
            if len(fields) == 9 and fields[2] in TX_TYPES:
                total += 1
    return total


def load_decision_report(path):
    report = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            report[row["transcript_id"]] = row
    return report


def verdict(model, isoseq_exact, junctions_supported, locus_reads, coverage, depth, args):
    if model.cds_introns:
        if isoseq_exact >= args.min_molecules:
            return "exact"
        if junctions_supported:
            return "partial"
        if depth > 0:
            return "depth_only"
        return "none" if locus_reads else "untestable"
    if isoseq_exact >= args.min_molecules:
        return "exact"
    if coverage >= 0.5 and depth >= 10:
        return "depth_only"
    return "none" if locus_reads else "untestable"


def evaluate_model(model, iso, sj, depth, args):
    exact = iso.exact_support(model, args.min_coverage) if len(iso) else 0
    supported = iso_junctions = short_read_junctions = 0
    for intron in model.cds_introns:
        unique, _ = sj.get(model, intron)
        molecules = iso.junction_support(model, intron)
        if unique >= args.min_sj or molecules >= args.min_molecules:
            supported += 1
        if molecules >= args.min_molecules:
            iso_junctions += 1
        if unique >= args.min_sj:
            short_read_junctions += 1
    coverage, depth_value, _, _ = depth.get(model)
    locus_reads = len(iso.overlapping(model.chrom, model.cds[0][0], model.cds[-1][1])) if len(iso) else 0
    return {
        "isoseq_locus_reads": locus_reads, "isoseq_exact": exact, "isoseq_junctions": iso_junctions,
        "short_read_junctions": short_read_junctions, "junctions_supported": supported,
        "junctions_total": model.junctions_total, "cds_depth": f"{depth_value:.3f}",
        "cds_coverage": f"{coverage:.3f}",
        "verdict": verdict(model, exact, supported, locus_reads, coverage, depth_value, args),
    }


def summarize(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["tier"]].append(row)
        if row["evidence_class"]:
            groups[f"{row['tier']}:{row['evidence_class']}"].append(row)
    by_group = {}
    for name, items in sorted(groups.items()):
        counts = Counter(row["verdict"] for row in items)
        testable = sum(counts[verdict] for verdict in VERDICTS if verdict != "untestable")
        by_group[name] = {
            "n": len(items), "testable": testable,
            **{verdict: counts[verdict] for verdict in VERDICTS},
            "exact_rate": round(counts["exact"] / testable, 4) if testable else None,
            "supported_rate": round((counts["exact"] + counts["partial"]) / testable, 4) if testable else None,
        }
    return by_group


def run(argv=None):
    args = parse_args(argv)
    genome = Genome(args.genome)
    sources = [("final", args.gff)]
    if args.weak_gff:
        sources.append(("weak", args.weak_gff))
    if args.dropped_gff:
        sources.append(("dropped", args.dropped_gff))
    tagged = []
    skipped = 0
    for tier, path in sources:
        loaded = parse_gff(path, tier)
        skipped += count_transcripts(path) - len(loaded)
        tagged.extend((tier, model) for model in loaded)
    if not tagged:
        raise RuntimeError("GFF3 中没有含 CDS 的转录本")
    models = [model for _, model in tagged]
    iso = IsoIndex(load_iso_chains(args.isoseq, genome))
    sj = SJIndex()
    depth = DepthIndex(args.bam, models)
    load_bam_junctions(args.bam, genome, sj, depth)
    report = load_decision_report(args.decision_report) if args.decision_report else {}
    rows = []
    for tier, model in tagged:
        row = {"gene_id": model.gene_id, "transcript_id": model.tx_id, "tier": tier,
               "source_model": model.source_model, "chrom": model.chrom, "strand": model.strand,
               "start": model.cds[0][0], "end": model.cds[-1][1], "n_introns": model.junctions_total}
        row.update(evaluate_model(model, iso, sj, depth, args))
        extra = report.get(model.tx_id, {})
        row.update(evidence_class=extra.get("evidence_class", ""), reason=extra.get("reason", ""),
                   selection=extra.get("selection", ""))
        if extra.get("output_tier"):
            row["tier"] = extra["output_tier"]
        rows.append(row)
    rows.sort(key=lambda row: (natural_key(row["chrom"]), row["start"], row["tier"], row["transcript_id"]))
    os.makedirs(args.outdir, exist_ok=True)
    with open(os.path.join(args.outdir, "validation.tsv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    by_group = summarize(rows)
    counts = Counter(row["verdict"] for row in rows)
    summary = {
        "refanno_validate": True, "inputs": dict(Counter(tier for tier, _ in tagged)),
        "noncoding_transcripts_skipped": skipped, "isoseq_chains": len(iso), "short_read_bams": len(args.bam),
        "junctions": sum(len(values) for values in sj.data.values()),
        "parameters": {"min_molecules": args.min_molecules, "min_coverage": args.min_coverage, "min_sj": args.min_sj},
        "verdicts": dict(counts), "groups": by_group,
    }
    write_json(os.path.join(args.outdir, "validation_summary.json"), summary)
    with open(os.path.join(args.outdir, "validation_by_class.tsv"), "w", newline="") as handle:
        fields = ["group", "n", "testable", *VERDICTS, "exact_rate", "supported_rate"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for name, values in by_group.items():
            writer.writerow({"group": name, **values})
    print(json.dumps({key: summary[key] for key in ("inputs", "verdicts")}, ensure_ascii=False), flush=True)
    print(f"输出目录：{args.outdir}", flush=True)
    return summary


def main(argv=None):
    try:
        run(argv)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
