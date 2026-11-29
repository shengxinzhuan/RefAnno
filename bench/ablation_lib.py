"""汇总消融矩阵的无参考校验结果：读 <root>/<variant>/{summary.json,validate/validation_summary.json}，
给出 final/weak/备选规模与 Iso-seq 校验率，以及相对 baseline 的差值。用于没有参考注释、只能靠
Iso-seq / 读段校验的场景（有参考时用 75_ablation_table.py）。"""
import csv
import json
from pathlib import Path

FIELDS = ["variant", "final_genes", "weak_genes", "alternative_transcripts",
          "final_exact_rate", "final_supported_rate", "weak_exact_rate",
          "delta_exact_rate", "delta_supported_rate", "delta_final_genes"]


def load_variant(root, name):
    summary_path = Path(root) / name / "summary.json"
    validate_path = Path(root) / name / "validate" / "validation_summary.json"
    if not summary_path.is_file():
        return None
    summary = json.loads(summary_path.read_text())
    validate = json.loads(validate_path.read_text()) if validate_path.is_file() else {}
    return summary, validate


def rate(validate, group, key):
    value = validate.get("groups", {}).get(group, {}).get(key)
    return "" if value is None else value


def variant_names(root, baseline="baseline"):
    names = sorted(path.parent.name for path in Path(root).glob("*/summary.json"))
    return sorted(names, key=lambda name: (name != baseline, name))


def collect(root, names, baseline="baseline"):
    base = load_variant(root, baseline)
    base_exact = rate(base[1], "final", "exact_rate") if base else ""
    base_supported = rate(base[1], "final", "supported_rate") if base else ""
    base_final = base[0].get("final_genes") if base else None
    rows = []
    for name in names:
        loaded = load_variant(root, name)
        if loaded is None:
            continue
        summary, validate = loaded
        exact = rate(validate, "final", "exact_rate")
        supported = rate(validate, "final", "supported_rate")
        final_genes = summary.get("final_genes")
        rows.append({
            "variant": name,
            "final_genes": final_genes,
            "weak_genes": summary.get("weak_genes"),
            "alternative_transcripts": summary.get("alternative_transcripts"),
            "final_exact_rate": exact,
            "final_supported_rate": supported,
            "weak_exact_rate": rate(validate, "weak", "exact_rate"),
            "delta_exact_rate": round(exact - base_exact, 4) if exact != "" and base_exact != "" else "",
            "delta_supported_rate": round(supported - base_supported, 4)
            if supported != "" and base_supported != "" else "",
            "delta_final_genes": final_genes - base_final
            if final_genes is not None and base_final is not None else "",
        })
    return rows


def write(root, rows):
    path = Path(root) / "ablation_validation.tsv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return path
