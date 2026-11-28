#!/usr/bin/env bash
# 一键复现某物种的基准评测：下载数据 → 比对 → 输入集 → 四工具 → 分层 → 指标。
# 用法: bash bench/run_all.sh ath [threads] [steps...]
#   steps: fetch align inputs tools strata metrics（默认全部）
# 状态: align/inputs/tools 三步含 M0 待验证命令（见各脚本内 TODO），跑通前不要把结果当定稿。
set -euo pipefail
code=${1:?species code, e.g. ath}
threads=${2:-16}
shift 2 || true
steps=${*:-fetch align inputs tools strata metrics}
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/.." && pwd)
data=${BENCH_DATA:-$root/bench/data/$code}
out=${BENCH_RESULTS:-$root/bench/results/$code}
mkdir -p "$data" "$out"
for step in $steps; do
  case "$step" in
    fetch) python3 "$here/00_fetch.py" "$here/config/$code.json" --outdir "$data" ;;
    align) bash "$here/10_align.sh" "$data" "$threads" ;;
    inputs) bash "$here/20_inputs.sh" "$data" "$threads" ;;
    tools) bash "$here/30_run_tools.sh" "$data" "$out/tools" "$threads" ${TOOLS:-refanno} ;;
    strata)
      sets=(); for name in helixer annevo braker; do [ -f "$data/sets/$name.gff3" ] && sets+=(--set "$name=$data/sets/$name.gff3"); done
      bams=(); for bam in "$data"/bam/*.bam; do case "$bam" in *.iso.bam) ;; *) bams+=(--bam "$bam");; esac; done
      isos=(); for iso in "$data"/bam/*.iso.bam; do [ -f "$iso" ] && isos+=(--isoseq "$iso"); done
      python3 "$here/35_strata.py" --reference "$data/annotation.gff3" --genome "$data/genome.fa" "${sets[@]}" "${bams[@]}" "${isos[@]}" --out "$out/strata.tsv" ;;
    metrics)
      preds=(); for tool in refanno evm mikado pasa tsebra; do [ -f "$out/tools/$tool/$tool.gff3" ] && preds+=(--pred "$tool=$out/tools/$tool/$tool.gff3"); done
      python3 "$here/40_metrics.py" --species "$code" --reference "$data/annotation.gff3" --genome "$data/genome.fa" \
        --strata "$out/strata.tsv" "${preds[@]}" --outdir "$out" ;;
    *) echo "unknown step $step" >&2; exit 1 ;;
  esac
done
echo "results: $out/metrics.tsv, $out/summary.md"
