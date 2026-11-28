"""基准指标库：预测 GFF3 对参考 GFF3 的四级指标、ORF 质量与分层指标。供 bench/40_metrics.py 与测试共用。"""
import csv
import json
import os

from refanno.matching import SINGLE_EXON_OVERLAP, match_annotation
from refanno.models import ORF_LABELS, orf_label, orf_status

LEVELS = ["gene", "transcript", "exon", "intron"]
ROW_FIELDS = ["species", "tool", "level", "stratum", "tp", "fp", "fn", "precision", "recall", "f1",
              "n_predicted", "n_reference", "extra"]


def orf_summary(models, genome):
    counts = {label: 0 for label in ORF_LABELS}
    for model in models:
        counts[orf_label(orf_status(genome.cds_sequence(model)))] += 1
    return {"n": len(models), **counts}


def evaluate(reference, predictions, genome=None, strata=None, single_exon_overlap=SINGLE_EXON_OVERLAP):
    """reference/predictions 为 parse_gff 返回的 Model 列表；strata 为 {名称: {参考基因 ID: 分层值}}。"""
    result = {}
    for tool, models in predictions.items():
        overall = match_annotation(models, reference, single_exon_overlap=single_exon_overlap)
        entry = {"overall": overall}
        if genome is not None:
            primary = {}
            for model in models:
                primary.setdefault(model.gene_id, model)
            entry["orf"] = orf_summary(primary.values(), genome)
        if strata:
            entry["strata"] = {}
            for name, values in strata.items():
                groups = {}
                for gene, value in values.items():
                    groups.setdefault(value, set()).add(gene)
                entry["strata"][name] = {
                    value: match_annotation(models, reference, reference_gene_subset=genes,
                                            single_exon_overlap=single_exon_overlap)
                    for value, genes in sorted(groups.items(), key=lambda pair: str(pair[0]))}
        result[tool] = entry
    return result


def to_rows(species, result):
    rows = []

    def add(tool, level, stratum, metrics, extra=""):
        rows.append({"species": species, "tool": tool, "level": level, "stratum": stratum,
                     **{key: metrics.get(key, "") for key in ("tp", "fp", "fn", "precision", "recall", "f1",
                                                              "n_predicted", "n_reference")},
                     "extra": extra})

    for tool, entry in result.items():
        for level in LEVELS:
            metrics = entry["overall"][level]
            extra = ",".join(f"{key}={metrics[key]}" for key in ("merges", "splits", "contained") if key in metrics)
            add(tool, level, "all", metrics, extra)
        if "orf" in entry:
            orf = entry["orf"]
            rows.append({"species": species, "tool": tool, "level": "orf", "stratum": "all", "tp": orf["complete"],
                         "fp": "", "fn": "", "precision": round(orf["complete"] / orf["n"], 4) if orf["n"] else "",
                         "recall": "", "f1": "", "n_predicted": orf["n"], "n_reference": "",
                         "extra": ",".join(f"{label}={orf[label]}" for label in ORF_LABELS if label != "complete")})
        for name, groups in entry.get("strata", {}).items():
            for value, metrics in groups.items():
                for level in LEVELS:
                    add(tool, level, f"{name}={value}", metrics[level])
    return rows


def write_outputs(outdir, species, result):
    os.makedirs(outdir, exist_ok=True)
    rows = to_rows(species, result)
    with open(os.path.join(outdir, "metrics.tsv"), "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=ROW_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with open(os.path.join(outdir, "metrics.json"), "w") as handle:
        json.dump(result, handle, ensure_ascii=False, indent=1)
    lines = [f"# {species} benchmark metrics", "",
             "| Tool | Gene P | Gene R | Gene F1 | Tx P | Tx R | Exon F1 | Intron F1 | Merges | Splits | Complete ORF |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for tool, entry in result.items():
        overall = entry["overall"]
        orf = entry.get("orf", {})
        orf_cell = f"{orf['complete'] / orf['n']:.3f}" if orf and orf["n"] else "-"
        lines.append(
            f"| {tool} | {overall['gene']['precision']:.3f} | {overall['gene']['recall']:.3f} | {overall['gene']['f1']:.3f} "
            f"| {overall['transcript']['precision']:.3f} | {overall['transcript']['recall']:.3f} "
            f"| {overall['exon']['f1']:.3f} | {overall['intron']['f1']:.3f} | {overall['gene']['merges']} "
            f"| {overall['gene']['splits']} | {orf_cell} |")
    with open(os.path.join(outdir, "summary.md"), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return rows
