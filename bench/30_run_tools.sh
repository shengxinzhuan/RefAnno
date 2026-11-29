#!/usr/bin/env bash
# 同一输入下运行 RefAnno / EVM / Mikado / PASA（可选 TSEBRA）。每个工具的完整命令与版本写入 <out>/CMD.txt。
# 用法: bash bench/30_run_tools.sh <data_dir> <out_dir> <threads> [tools...]
#
# 约定输入（由 10_align.sh / 20_inputs.sh 生成）：
#   <data>/genome.fa             基因组（FASTA）
#   <data>/annotation.gff3       参考注释（仅评测用，不喂给工具）
#   <data>/sets/{helixer,annevo,braker,miniprot}.gff3
#   <data>/relative.proteins.faa 近缘蛋白
#   <data>/bam/*.bam             二代比对；<data>/bam/*.iso.bam 三代比对
#   <data>/transcripts.fa        PASA 的转录本证据（可选；没有则跳过 pasa）
#
# 依赖的环境变量：
#   EVM_BIN            EVidenceModeler 可执行文件（默认从 PATH 找）
#   MIKADO_SCORING     Mikado scoring yaml（默认取安装包里的 plant.yaml）
#   PASAHOME           PASA 安装目录（conda 激活时自动导出）
set -euo pipefail
data=${1:?data dir}
out=${2:?out dir}
threads=${3:-16}
shift 3 || true
tools=${*:-refanno}
mkdir -p "$out"
record() { echo "$(date -u +%FT%TZ) $*" >> "$out/CMD.txt"; }

bams=$(ls "$data"/bam/*.bam 2>/dev/null | grep -v '\.iso\.bam$' | tr '\n' ' ' || true)
isos=$(ls "$data"/bam/*.iso.bam 2>/dev/null | tr '\n' ' ' || true)

repo=$(cd "$(dirname "$0")/.." && pwd)
refanno_python=${REFANNO_PYTHON:-python3}
sets=(); input_sets=()
for name in helixer annevo braker; do
  [ -s "$data/sets/$name.gff3" ] && sets+=("$name=$data/sets/$name.gff3")
done
input_sets=("${sets[@]}")
[ -s "$data/sets/miniprot.gff3" ] && input_sets+=("miniprot=$data/sets/miniprot.gff3")
if [ ${#input_sets[@]} -lt 2 ]; then
  echo "need at least two input sets among $data/sets/{helixer,annevo,braker,miniprot}.gff3" >&2
  exit 1
fi
set_args=(); gff_args=(); evm_args=(); set_paths=()
for item in "${input_sets[@]}"; do
  set_args+=(--set "$item")
  gff_args+=(--gff "$item")
  set_paths+=("${item#*=}")
done
for item in "${sets[@]}"; do evm_args+=(--gff "$item"); done
mikado_gffs=$(IFS=,; echo "${set_paths[*]}")
echo "input sets: ${input_sets[*]}"

for tool in $tools; do
  case "$tool" in
    refanno)
      args=("${set_args[@]}" --genome "$data/genome.fa" --threads "$threads")
      [ -s "$data/relative.proteins.faa" ] && args+=(--proteins "$data/relative.proteins.faa")
      [ -s "$data/sets/miniprot.gff3" ] && args+=(--miniprot-gff "$data/sets/miniprot.gff3")
      for bam in $bams; do args+=(--bam "$bam"); done
      for iso in $isos; do args+=(--isoseq "$iso"); done
      [ -n "$isos" ] && args+=(--utr-consensus)
      [ -n "${MINISPLICE:-}" ] && args+=(--minisplice "$MINISPLICE")
      "$refanno_python" "$repo/RefAnno.py" "${args[@]}" --outdir "$out/refanno"
      record "refanno $("$refanno_python" "$repo/RefAnno.py" --version) ${args[*]} --outdir $out/refanno"
      python3 - "$out/refanno" <<'EOF'
import os, sys
out = sys.argv[1]
final = open(os.path.join(out, "final.gff3")).read()
weak = open(os.path.join(out, "weak.gff3")).read()
open(os.path.join(out, "refanno.gff3"), "w").write(final + weak)
EOF
      ;;
    evm)
      # EVM 不处理 isoform：prep_evm.py 每基因折叠为最长 CDS，并把 source 改成来源标签 + ID 加前缀。
      evm_bin=${EVM_BIN:-$(command -v EVidenceModeler || true)}
      if [ -z "$evm_bin" ]; then echo "skip evm: EVidenceModeler not in PATH (set EVM_BIN)" >&2; continue; fi
      evmutils=$(dirname "$evm_bin")/EvmUtils
      work="$out/evm"; mkdir -p "$work/prep"
      if [ ${#sets[@]} -lt 1 ]; then echo "skip evm: need at least one de novo set (helixer/annevo/braker)" >&2; continue; fi
      if [ ! -s "$data/sets/miniprot.gff3" ]; then echo "skip evm: need <data>/sets/miniprot.gff3" >&2; continue; fi
      python3 "$(dirname "$0")/prep_evm.py" "${evm_args[@]}" --out "$work/prep/gene_predictions.gff3"
      python3 "$evmutils/misc/miniprot_GFF_2_EVM_alignment_GFF3.py" \
        "$data/sets/miniprot.gff3" > "$work/prep/protein_alignments.gff3"
      {
        for item in "${sets[@]}"; do printf 'ABINITIO_PREDICTION\t%s\t1\n' "${item%%=*}"; done
        printf 'PROTEIN\tminiprot\t1\n'
      } > "$work/prep/weights.txt"
      "$evmutils/partition_EVM_inputs.pl" --partition_dir "$work/partitions" \
        --genome "$data/genome.fa" --gene_predictions "$work/prep/gene_predictions.gff3" \
        --protein_alignments "$work/prep/protein_alignments.gff3" \
        --segmentSize 3000000 --overlapSize 100000 --partition_listing "$work/partitions_list.out"
      "$evmutils/write_EVM_commands.pl" --genome "$data/genome.fa" \
        --gene_predictions "$work/prep/gene_predictions.gff3" \
        --protein_alignments "$work/prep/protein_alignments.gff3" \
        --weights "$work/prep/weights.txt" --partitions "$work/partitions_list.out" \
        --output_file_name evm.out > "$work/commands.list"
      ( cd "$work" && xargs -P "$threads" -I{} bash -c '{}' < commands.list )
      "$evmutils/recombine_EVM_partial_outputs.pl" --partitions "$work/partitions_list.out" --output_file_name evm.out
      "$evmutils/convert_EVM_outputs_to_GFF3.pl" --partitions "$work/partitions_list.out" \
        --output evm.out --genome "$data/genome.fa"
      { echo '##gff-version 3'; find "$work/partitions" -name 'evm.out.gff3' -exec cat {} + | grep -v '^#'; } > "$out/evm/evm.gff3"
      record "evm $($evm_bin --version 2>&1 | head -1) partition/write/recombine/convert; weights=$work/prep/weights.txt"
      ;;
    mikado)
      if ! command -v mikado >/dev/null 2>&1; then echo "skip mikado: mikado not in PATH" >&2; continue; fi
      work="$out/mikado"; mkdir -p "$work"
      scoring=${MIKADO_SCORING:-$(python3 -c 'import os, Mikado; print(os.path.join(os.path.dirname(Mikado.__file__), "configuration", "scoring_files", "plant.yaml"))')}
      mikado configure --gff "$mikado_gffs" \
        --reference "$data/genome.fa" --scoring "$scoring" "$work/mikado.yaml"
      ( cd "$work" && mikado prepare --json-conf mikado.yaml -p "$threads" )
      td=$(dirname "$(command -v mikado)")/../opt/transdecoder/util
      ( cd "$work" && "$td/TransDecoder.LongOrfs" -t mikado_prepared.fasta -O td )
      ( cd "$work" && "$td/TransDecoder.Predict" -t mikado_prepared.fasta -O td )
      ( cd "$work" && mikado serialise --json-conf mikado.yaml --genome "$data/genome.fa" \
          --transcripts mikado_prepared.fasta --orfs td/mikado_prepared.fasta.transdecoder.bed -p "$threads" )
      ( cd "$work" && mikado pick --json-conf mikado.yaml --subloci-out mikado.subloci.gff3 \
          --loci-out mikado.loci.gff3 --pad -p "$threads" )
      cp "$work/mikado.loci.gff3" "$out/mikado/mikado.gff3"
      record "mikado $(mikado --version 2>&1 | tail -1) scoring=$scoring; prepare/serialise/pick"
      ;;
    pasa)
      if [ -z "${PASAHOME:-}" ] || ! command -v Launch_PASA_pipeline.pl >/dev/null 2>&1; then
        echo "skip pasa: activate the PASA env first (conda run -n refanno_bench ...)" >&2
        continue
      fi
      if [ ! -s "$data/transcripts.fa" ]; then
        echo "skip pasa: need <data>/transcripts.fa (transcript evidence)" >&2
        continue
      fi
      work="$out/pasa"; mkdir -p "$work"
      python3 "$(dirname "$0")/prep_evm.py" --no-collapse "${gff_args[@]}" --out "$work/combined.gff3"
      awk '/^>/{print ">" substr($1, 2); next} {print}' "$data/genome.fa" > "$work/genome.pasa.fa"
      awk '/^>/{print ">" substr($1, 2); next} {print}' "$data/transcripts.fa" > "$work/transcripts.pasa.fa"
      cat > "$work/alignAssembly.config" <<EOF
DATABASE=$work/pasa.sqlite
validate_alignments_in_db.dbi:--MIN_PERCENT_ALIGNED=80
validate_alignments_in_db.dbi:--MIN_AVG_PER_ID=95
subcluster_builder.dbi:-m=50
EOF
      cat > "$work/annotCompare.config" <<EOF
DATABASE=$work/pasa.sqlite
cDNA_annotation_comparer.dbi:--MIN_PERCENT_OVERLAP=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_PROT_CODING=70
cDNA_annotation_comparer.dbi:--MIN_PERID_PROT_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_LENGTH_FL_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_LENGTH_NONFL_COMPARE=70
cDNA_annotation_comparer.dbi:--MIN_FL_ORF_SIZE=50
cDNA_annotation_comparer.dbi:--MIN_PERCENT_ALIGN_LENGTH=70
cDNA_annotation_comparer.dbi:--MIN_PERCENT_OVERLAP_GENE_REPLACE=70
cDNA_annotation_comparer.dbi:--STOMP_HIGH_PERCENTAGE_OVERLAPPING_GENE=0
cDNA_annotation_comparer.dbi:--TRUST_FL_STATUS=1
cDNA_annotation_comparer.dbi:--MAX_UTR_EXONS=5
EOF
      ( cd "$work" && Launch_PASA_pipeline.pl -c alignAssembly.config -C -R \
          -g genome.pasa.fa -t transcripts.pasa.fa --ALIGNERS gmap --CPU "$threads" )
      ( cd "$work" && Launch_PASA_pipeline.pl -c annotCompare.config -A -L \
          -g genome.pasa.fa -t transcripts.pasa.fa --annots combined.gff3 --CPU "$threads" )
      cp $(ls -t "$work"/*.gene_structures_post_PASA_updates.*.gff3 | head -1) "$out/pasa/pasa.gff3"
      record "pasa $(grep -m1 version "$PASAHOME"/Launch_PASA_pipeline.pl 2>/dev/null || echo PASA) alignAssembly+annotationCompare; sqlite=$work/pasa.sqlite"
      ;;
    tsebra)
      echo "TODO tsebra: see bench/README.md" >&2
      ;;
    *) echo "unknown tool $tool" >&2; exit 1 ;;
  esac
done
ls -1 "$out"/*/ 2>/dev/null || true
