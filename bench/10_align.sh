#!/usr/bin/env bash
# 二代 RNA-seq（STAR 两遍）与 Iso-seq（minimap2）比对，参数与 README「推荐比对参数」一致。
# 用法: bash bench/10_align.sh <data_dir> <threads>
#   data_dir 下需有 genome.fa、fastq/*.R1.fastq.gz|*.R2.fastq.gz、isoseq/*.fastq.gz
# 状态: 参数来自 README；在真实数据上首次运行属于 M0 验证内容。
set -euo pipefail
data=${1:?data dir}
threads=${2:-16}
star=${STAR:-STAR}
minimap2=${MINIMAP2:-minimap2}
samtools=${SAMTOOLS:-samtools}

mkdir -p "$data/star_index" "$data/bam" "$data/logs"
if [ ! -f "$data/genome.fa" ]; then
  if [ -f "$data/genome.fa.gz" ]; then gunzip -k "$data/genome.fa.gz"; else echo "missing $data/genome.fa"; exit 1; fi
fi
if [ ! -f "$data/star_index/SA" ]; then
  "$star" --runMode genomeGenerate --runThreadN "$threads" --genomeDir "$data/star_index" \
    --genomeFastaFiles "$data/genome.fa" --outFileNamePrefix "$data/logs/star_index_" > "$data/logs/star_index.log" 2>&1
fi
for r1 in "$data"/fastq/*.R1.fastq.gz; do
  sample=$(basename "$r1" .R1.fastq.gz)
  r2="$data/fastq/$sample.R2.fastq.gz"
  [ -f "$data/bam/$sample.bam" ] && { echo "skip $sample"; continue; }
  "$star" --genomeDir "$data/star_index" --readFilesIn "$r1" "$r2" --readFilesCommand zcat \
    --runThreadN "$threads" --twopassMode Basic --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
    --outFilterMultimapNmax 200 --outFilterMultimapScoreRange 50 --outFilterMismatchNmax 50 \
    --outSAMattributes NH HI AS nM NM MD jM jI XS MC --outSAMprimaryFlag AllBestScore \
    --outSAMtype BAM SortedByCoordinate --genomeLoad NoSharedMemory \
    --outFileNamePrefix "$data/bam/$sample." > "$data/logs/star_$sample.log" 2>&1
  mv "$data/bam/$sample.Aligned.sortedByCoord.out.bam" "$data/bam/$sample.bam"
  "$samtools" index -c "$data/bam/$sample.bam"
done
for fq in "$data"/isoseq/*.fastq.gz; do
  sample=$(basename "$fq" .fastq.gz)
  [ -f "$data/bam/$sample.iso.bam" ] && { echo "skip $sample"; continue; }
  "$minimap2" -ax splice:hq -ub --secondary=no -t "$threads" "$data/genome.fa" "$fq" 2> "$data/logs/minimap2_$sample.log" \
    | "$samtools" sort -@ 8 -o "$data/bam/$sample.iso.bam" -
  "$samtools" index -c "$data/bam/$sample.iso.bam"
done
echo "BAM files:"; ls -1 "$data"/bam/*.bam
