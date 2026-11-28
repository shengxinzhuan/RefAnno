"""refanno calibrate：用可信参考注释度量每个证据等级 / 置信色带的真实正确率。

读取 RefAnno 输出（final/weak GFF3 的基因属性），按 matching.py 的定义对参考做匹配，
输出每个等级的 precision 与 Wilson 95% 置信区间。匹配口径与 bench 评测完全一致。
"""
import argparse
import csv
import json
import math
import os
import sys
from collections import defaultdict

from .audit import write_json
from .evidence import parse_gff
from .matching import SINGLE_EXON_OVERLAP, match_annotation
from .models import attrs, natural_key
from .output import CONFIDENCE_TIERS, confidence_score

BAND_NAMES = {"26,152,80": "green", "230,171,2": "yellow", "244,109,67": "orange", "150,150,150": "gray"}
BANDS = ["red", "green", "yellow", "orange", "gray"]
PER_GENE_FIELDS = ["gene_id", "tier", "evidence_class", "band", "score", "status", "reference_genes",
                   "reference_transcripts", "n_transcripts", "chrom", "start", "end", "junctions_supported",
                   "junctions_total", "flag_review"]
SUMMARY_FIELDS = ["tier", "evidence_class", "band", "n", "exact", "contained", "unmatched", "precision",
                  "wilson95_low", "wilson95_high"]


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="refanno calibrate",
        description="用可信参考注释度量 RefAnno 各证据等级与置信色带的正确率（需要参考注释）")
    parser.add_argument("--gff", required=True, help="RefAnno final.gff3，tier 记为 final")
    parser.add_argument("--weak-gff", help="可选 RefAnno weak.gff3，tier 记为 weak")
    parser.add_argument("--reference", required=True, help="可信参考注释 GFF3（含 CDS）")
    parser.add_argument("--subset", help="可选文件，每行一个参考基因 ID；只对这些基因计 recall")
    parser.add_argument("--single-exon-overlap", type=float, default=SINGLE_EXON_OVERLAP,
                        help="单外显子转录本判为匹配所需的 CDS 互覆比例")
    parser.add_argument("--outdir", required=True)
    return parser.parse_args(argv)


def read_gene_attributes(path):
    genes = {}
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 9 and fields[2] in {"gene", "pseudogene"}:
                values = attrs(fields[8])
                if values.get("ID"):
                    genes[values["ID"]] = values
    return genes


def decorate(models, gene_attrs):
    for model in models:
        values = gene_attrs.get(model.gene_id, {})
        model.review = [flag for flag in values.get("flag_review", "").split(",") if flag]
        try:
            model.junctions_supported = int(values.get("junctions_supported", 0))
        except ValueError:
            model.junctions_supported = 0
        model.evidence_class = values.get("evidence_class", "")
    return models


def band_for(model):
    if "internal_stop" in model.review:
        return "red", confidence_score(model, getattr(model, "evidence_class", ""))
    score = confidence_score(model, getattr(model, "evidence_class", ""))
    for threshold, rgb in CONFIDENCE_TIERS:
        if score >= threshold:
            return BAND_NAMES[rgb], score
    return "gray", score


def wilson(successes, total, z=1.96):
    if not total:
        return None, None
    proportion = successes / total
    denominator = 1 + z * z / total
    center = (proportion + z * z / (2 * total)) / denominator
    half = z * math.sqrt(proportion * (1 - proportion) / total + z * z / (4 * total * total)) / denominator
    return round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)


def summarize(rows, keys):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(str(row[key]) for key in keys)].append(row)
    tables = []
    for values, items in sorted(groups.items()):
        exact = sum(row["status"] == "exact" for row in items)
        low, high = wilson(exact, len(items))
        tables.append({**dict(zip(keys, values)), "n": len(items), "exact": exact,
                       "contained": sum(row["status"] == "contained" for row in items),
                       "unmatched": sum(row["status"] == "unmatched" for row in items),
                       "precision": round(exact / len(items), 4), "wilson95_low": low, "wilson95_high": high})
    return tables


def write_table(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def run(argv=None):
    args = parse_args(argv)
    sources = [("final", args.gff)]
    if args.weak_gff:
        sources.append(("weak", args.weak_gff))
    predicted = []
    for tier, path in sources:
        predicted.extend(decorate(parse_gff(path, tier), read_gene_attributes(path)))
    reference = parse_gff(args.reference, "reference")
    if not predicted or not reference:
        raise RuntimeError("预测或参考 GFF3 中没有含 CDS 的转录本")
    subset = None
    if args.subset:
        with open(args.subset) as handle:
            subset = {line.strip() for line in handle if line.strip() and not line.startswith("#")}
    result = match_annotation(predicted, reference, reference_gene_subset=subset,
                              single_exon_overlap=args.single_exon_overlap)
    by_gene = {row["gene_id"]: row for row in result["per_predicted_gene"]}
    per_gene = []
    for model in predicted:
        row = by_gene[model.gene_id]
        band, score = band_for(model)
        per_gene.append({
            "gene_id": model.gene_id, "tier": model.set_name, "evidence_class": getattr(model, "evidence_class", ""),
            "band": band, "score": score, "status": row["status"],
            "reference_genes": ",".join(row["reference_genes"]), "reference_transcripts": ",".join(row["reference_transcripts"]),
            "n_transcripts": row["n_transcripts"], "chrom": row["chrom"], "start": row["start"], "end": row["end"],
            "junctions_supported": model.junctions_supported, "junctions_total": model.junctions_total,
            "flag_review": ",".join(sorted(set(model.review))),
        })
    per_gene.sort(key=lambda row: (natural_key(row["chrom"]), row["start"], row["gene_id"]))
    by_class = summarize(per_gene, ["tier", "evidence_class"])
    by_band = summarize(per_gene, ["tier", "band"])
    os.makedirs(args.outdir, exist_ok=True)
    write_table(os.path.join(args.outdir, "per_gene.tsv"), per_gene, PER_GENE_FIELDS)
    write_table(os.path.join(args.outdir, "calibration_by_class.tsv"), by_class, ["tier", "evidence_class"] + SUMMARY_FIELDS[3:])
    write_table(os.path.join(args.outdir, "calibration_by_band.tsv"), by_band, ["tier", "band"] + SUMMARY_FIELDS[3:])
    overall = {
        "predicted_genes": result["predicted"]["genes"], "reference_genes": result["reference"]["genes"],
        "gene_precision": result["gene"]["precision"], "gene_recall": result["gene"]["recall"],
        "transcript_precision": result["transcript"]["precision"], "transcript_recall": result["transcript"]["recall"],
        "intron_f1": result["intron"]["f1"], "merges": result["gene"]["merges"], "splits": result["gene"]["splits"],
    }
    write_json(os.path.join(args.outdir, "calibration.json"), {
        "inputs": {"gff": os.path.abspath(args.gff), "weak_gff": os.path.abspath(args.weak_gff) if args.weak_gff else "",
                   "reference": os.path.abspath(args.reference), "subset": len(subset) if subset else None},
        "parameters": {"single_exon_overlap": args.single_exon_overlap},
        "overall": overall, "by_class": by_class, "by_band": by_band,
    })
    print(json.dumps(overall, ensure_ascii=False), flush=True)
    for row in by_class:
        print(f"{row['tier']:5s} {row['evidence_class'] or '-':22s} n={row['n']:6d} precision={row['precision']:.3f} "
              f"[{row['wilson95_low']}, {row['wilson95_high']}]", flush=True)
    print(f"输出目录：{args.outdir}", flush=True)
    return overall


def main(argv=None):
    try:
        run(argv)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
