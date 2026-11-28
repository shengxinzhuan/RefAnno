#!/usr/bin/env python3
"""汇总消融结果：读取 <root>/<name>/metrics.tsv 与 summary.json，输出 <root>/ablation.tsv（相对 baseline 的差值）。"""
import csv
import json
import sys
from pathlib import Path

NAMES = ["baseline", "no-family-rescue", "no-splice-scores", "uniform-source-weights",
         "keep-locus-conflicts", "rank-by-source-weight"]
FIELDS = ["ablation", "tool", "gene_f1", "delta_gene_f1", "transcript_f1", "delta_transcript_f1", "intron_f1",
          "delta_intron_f1", "genes", "delta_genes", "review_genes", "final_genes", "weak_genes"]


def load(root, name):
    metrics_path = Path(root) / name / "metrics.tsv"
    summary_path = Path(root) / name / "summary.json"
    if not metrics_path.is_file() or not summary_path.is_file():
        return None
    with metrics_path.open() as handle:
        rows = {(row["tool"], row["level"]): row for row in csv.DictReader(handle, delimiter="\t")}
    summary = json.loads(summary_path.read_text())
    return rows, summary


def main():
    root = Path(sys.argv[1])
    baseline = load(root, "baseline")
    rows = []
    for name in NAMES:
        loaded = load(root, name)
        if loaded is None:
            continue
        metrics, summary = loaded
        for tool in sorted({key[0] for key in metrics}):
            base = baseline[0].get((tool, "gene")) if baseline else None
            row = {"ablation": name, "tool": tool}
            for level in ("gene", "transcript", "intron"):
                value = float(metrics[(tool, level)]["f1"])
                base_value = float(base["f1"]) if base and (tool, level) in baseline[0] else None
                row[f"{level}_f1"] = value
                row[f"delta_{level}_f1"] = round(value - base_value, 4) if base_value is not None else ""
            if tool == "refanno":
                base_summary = baseline[1] if baseline else {}
                row.update(genes=summary["genes"], review_genes=summary["review_genes"],
                           final_genes=summary["final_genes"], weak_genes=summary["weak_genes"],
                           delta_genes=summary["genes"] - base_summary.get("genes", summary["genes"]) if base_summary else "")
            rows.append(row)
    with (root / "ablation.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {root / 'ablation.tsv'} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
