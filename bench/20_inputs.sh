#!/usr/bin/env bash
# 生成基准输入集：helixer / annevo / braker3 / miniprot。每个集合的命令与版本写入 CMD.txt。
# 用法: bash bench/20_inputs.sh <data_dir> <threads>
# 命名只用中性名 helixer/annevo/braker/miniprot（egapx/eviann/e 会触发 RefAnno 默认 trusted）。
#
# 依赖的环境变量：
#   HELIXER_BIN        Helixer.py（默认取 helixer 环境）
#   HELIXER_MODEL      可选，--model-filepath
#   HELIXER_EXTRA      可选，追加给 Helixer.py 的参数（手动模型需 --subsequence-length 21384）
#   ANNEVO_HOME        ANNEVO 源码目录（含 annotation.py 与 saved_model/）
#   ANNEVO_PYTHON      ANNEVO 用的 python（numpy>=2 的环境需要指向 numpy<2 的 venv）
#   ANNEVO_MODEL       可选，默认按 ANNEVO_LINEAGE 取 saved_model/ANNEVO_<lineage>.pt
#   ANNEVO_LINEAGE     默认 Magnoliopsida（ath/osa）；dme 用 Insecta
#   BRAKER3_BIN        braker3 可执行文件（没有则跳过 braker）
#   INPUT_SETS        可选，逗号分隔要生成的集合（默认 helixer,annevo,braker,miniprot）。
#                     例如 osa 没有 ANNEVO 单子叶模型时用 INPUT_SETS=helixer,miniprot。
set -euo pipefail
data=${1:?data dir}
data=$(cd "$data" && pwd)  # ANNEVO 会 cd 到源码目录，相对路径会失效
threads=${2:-16}
mkdir -p "$data/sets" "$data/logs"
record() { echo "$(date -u +%FT%TZ) $*" >> "$data/sets/CMD.txt"; }
sets=${INPUT_SETS:-helixer,annevo,braker,miniprot}
want() { case ",$sets," in *",$1,"*) return 0 ;; *) return 1 ;; esac; }

# --- miniprot（近缘蛋白） ---
if want miniprot && [ ! -f "$data/sets/miniprot.gff3" ]; then
  miniprot -t "$threads" --gff --outn=1 "$data/genome.fa" "$data/relative.proteins.faa" > "$data/sets/miniprot.gff3"
  record "miniprot $(miniprot --version 2>&1 | head -1) -t $threads --gff --outn=1 genome.fa relative.proteins.faa"
fi

# --- Helixer ---
if want helixer && [ ! -f "$data/sets/helixer.gff3" ]; then
  helixer_bin=${HELIXER_BIN:-/public/home/senior007/miniconda3/envs/helixer/bin/Helixer.py}
  extra=()
  [ -n "${HELIXER_MODEL:-}" ] && extra+=(--model-filepath "$HELIXER_MODEL")
  [ -n "${HELIXER_EXTRA:-}" ] && extra+=($HELIXER_EXTRA)  # 手动模型通常还要 --subsequence-length 21384
  "$helixer_bin" --lineage "${HELIXER_LINEAGE:-land_plant}" \
    --fasta-path "$data/genome.fa" --gff-output-path "$data/sets/helixer.gff3" "${extra[@]}"
  record "Helixer $(python3 -c 'import helixer; print(helixer.__version__)' 2>/dev/null || echo unknown) --lineage ${HELIXER_LINEAGE:-land_plant} ${extra[*]:-} fasta-path=$data/genome.fa"
fi

# --- ANNEVO ---
if want annevo && [ ! -f "$data/sets/annevo.gff3" ]; then
  annevo_home=${ANNEVO_HOME:-/public/home/senior007/biosoft/ANNEVO-2.3.3}
  lineage=${ANNEVO_LINEAGE:-Magnoliopsida}
  model=${ANNEVO_MODEL:-$annevo_home/saved_model/ANNEVO_${lineage}.pt}
  annevo_python=${ANNEVO_PYTHON:-python}
  ( cd "$annevo_home" && "$annevo_python" annotation.py -g "$data/genome.fa" -m "$model" -l "$lineage" \
      -o "$data/sets/annevo.gff" -t "$threads" )
  mv "$data/sets/annevo.gff" "$data/sets/annevo.gff3"
  record "ANNEVO annotation.py -g genome.fa -m $model -l $lineage -o sets/annevo.gff3 -t $threads"
fi

# --- BRAKER3 ---
if want braker && [ ! -f "$data/sets/braker.gff3" ]; then
  if [ -n "${BRAKER3_BIN:-}" ]; then
    "$BRAKER3_BIN" --genome="$data/genome.fa" --bam=$(ls "$data"/bam/*.bam | grep -v '\.iso\.bam$' | tr '\n' ',' | sed 's/,$//') \
      --prot_seq="$data/relative.proteins.faa" --threads="$threads" --gff3 --workingdir="$data/braker3"
    cp "$data/braker3/braker.gff3" "$data/sets/braker.gff3"
    record "braker3 $($BRAKER3_BIN --version 2>&1 | head -1) --bam ... --prot_seq relative.proteins.faa --gff3"
  else
    echo "skip braker: set BRAKER3_BIN (braker3 not installed in refanno_bench)" >&2
  fi
fi

# --- 输入集统计 ---
python3 - "$data" <<'EOF'
import os
import sys

from refanno.evidence import parse_gff

data = sys.argv[1]
with open(os.path.join(data, "inputs_stats.tsv"), "w") as out:
    out.write("set\ttranscripts\tgenes\n")
    for name in ("helixer", "annevo", "braker", "miniprot"):
        path = os.path.join(data, "sets", f"{name}.gff3")
        if not os.path.isfile(path):
            continue
        models = parse_gff(path, name)
        out.write(f"{name}\t{len(models)}\t{len({m.gene_id for m in models})}\n")
EOF
cat "$data/inputs_stats.tsv"
