#!/usr/bin/env bash
# 参数敏感度：在一个物种上对四个关键阈值做单变量扫描，输出 <out_root>/sensitivity.tsv。
# 用法: REFANNO_CMD="refanno --set ... --genome ... --bam ..." bash bench/60_sensitivity.sh <out_root> <reference.gff3> <genome.fa>
set -euo pipefail
root=${1:?out root}
reference=${2:?reference gff3}
genome=${3:?genome fasta}
: "${REFANNO_CMD:?set REFANNO_CMD to the baseline refanno command}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$root"
run() {  # run <name> <extra args...>
  local name=$1; shift
  if [ ! -f "$root/$name/metrics.tsv" ]; then
    # shellcheck disable=SC2086
    $REFANNO_CMD "$@" --outdir "$root/$name" > "$root/$name.log" 2>&1
    python3 "$here/40_metrics.py" --species sensitivity --reference "$reference" --genome "$genome" \
      --pred "refanno=$root/$name/final.gff3" --pred "refanno_weak=$root/$name/weak.gff3" --outdir "$root/$name" > /dev/null
  fi
}
for value in 1 3 5 10; do run "min-sj-$value" --min-sj "$value"; done
for value in 0.1 0.3 0.5 0.8; do run "conflict-overlap-$value" --conflict-overlap "$value"; done
for value in 0.8 0.9 0.95; do run "min-cds-coverage-$value" --min-cds-coverage "$value"; done
python3 - "$root" <<'EOF'
import csv, json, sys
from pathlib import Path
root = Path(sys.argv[1])
rows = []
for directory in sorted(p for p in root.iterdir() if p.is_dir()):
    metrics = root / directory.name / "metrics.tsv"
    summary = root / directory.name / "summary.json"
    if not metrics.is_file():
        continue
    with metrics.open() as handle:
        table = {(r["tool"], r["level"]): r for r in csv.DictReader(handle, delimiter="\t")}
    s = json.loads(summary.read_text())
    row = {"run": directory.name, "gene_f1": table[("refanno", "gene")]["f1"], "transcript_f1": table[("refanno", "transcript")]["f1"],
           "intron_f1": table[("refanno", "intron")]["f1"], "genes": s["genes"], "final_genes": s["final_genes"],
           "weak_genes": s["weak_genes"], "review_genes": s["review_genes"]}
    rows.append(row)
with (root / "sensitivity.tsv").open("w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["run"], delimiter="\t")
    writer.writeheader(); writer.writerows(rows)
print(f"wrote {root / 'sensitivity.tsv'} ({len(rows)} rows)")
EOF
