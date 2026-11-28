#!/usr/bin/env bash
# 消融矩阵：baseline + 5 个单项消融，每个都跑一遍 RefAnno 并算指标。
# 用法: REFANNO_CMD="refanno --set helixer=... --genome ... --bam ... [--isoseq ... --proteins ... --minisplice ... --utr-consensus]" \
#       bash bench/70_ablation.sh <out_root> [<reference.gff3> <genome.fa>]
# 产出: <out_root>/{baseline,no-family-rescue,no-splice-scores,uniform-source-weights,keep-locus-conflicts,rank-by-source-weight}/
#       <out_root>/ablation.tsv（各开关相对 baseline 的 ΔF1 与 Δ基因数）
set -euo pipefail
root=${1:?out root}
reference=${2:-}
genome=${3:-}
: "${REFANNO_CMD:?set REFANNO_CMD to the baseline refanno command}"
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$root"
for flag in "" --no-family-rescue --no-splice-scores --uniform-source-weights --keep-locus-conflicts --rank-by-source-weight; do
  name=${flag:-baseline}; name=${name#--}
  if [ ! -f "$root/$name/summary.json" ]; then
    # shellcheck disable=SC2086
    $REFANNO_CMD $flag --outdir "$root/$name" > "$root/$name.log" 2>&1
  fi
  if [ -n "$reference" ] && [ ! -f "$root/$name/metrics.tsv" ]; then
    python3 "$here/40_metrics.py" --species ablation --reference "$reference" ${genome:+--genome "$genome"} \
      --pred "refanno=$root/$name/final.gff3" --pred "refanno_weak=$root/$name/weak.gff3" --outdir "$root/$name" > /dev/null
  fi
done
if [ -n "$reference" ]; then
  python3 "$here/75_ablation_table.py" "$root"
fi
echo "done: $root/ablation.tsv"
