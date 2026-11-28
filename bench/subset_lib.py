"""单染色体切片：从基因组、注释和 BAM 中抽一条染色体，供竞品工具的快速试跑（M0）。"""
import gzip
import os

import pysam


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def write_genome(path, chrom, out):
    with open_text(path) as handle, open(out, "w") as target:
        keep = False
        found = False
        for line in handle:
            if line.startswith(">"):
                keep = line[1:].split()[0] == chrom
                found = found or keep
            if keep:
                target.write(line)
    if not found:
        raise RuntimeError(f"{path} 中没有序列 {chrom}")


def write_gff(path, chrom, out):
    kept = 0
    with open_text(path) as handle, open(out, "w") as target:
        for line in handle:
            if line.startswith("#"):
                target.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) == 9 and fields[0] == chrom:
                target.write(line)
                kept += 1
    if not kept:
        raise RuntimeError(f"{path} 中没有 {chrom} 的注释行")
    return kept


def write_bam(path, chrom, out):
    with pysam.AlignmentFile(path, "rb") as source:
        if chrom not in source.references:
            raise RuntimeError(f"{path} 中没有参考序列 {chrom}")
        if not source.has_index():
            raise RuntimeError(f"{path} 没有索引，无法按区域抽取")
        header = source.header.to_dict()
        header["SQ"] = [seq for seq in header.get("SQ", []) if seq["SN"] == chrom]
        reads = 0
        with pysam.AlignmentFile(out, "wb", header=pysam.AlignmentHeader.from_dict(header)) as target:
            for read in source.fetch(chrom):
                target.write(read)
                reads += 1
    pysam.index(out)
    return reads


def subset(genome, annotation, chrom, outdir, bams=(), isoseq=()):
    os.makedirs(outdir, exist_ok=True)
    write_genome(genome, chrom, os.path.join(outdir, "genome.fa"))
    lines = write_gff(annotation, chrom, os.path.join(outdir, "annotation.gff3"))
    outputs = {"gff_lines": lines, "bam": {}, "isoseq": {}}
    for paths, role in ((bams, "bam"), (isoseq, "isoseq")):
        for path in paths:
            name = os.path.basename(path)
            target = os.path.join(outdir, f"{role}.{name}")
            outputs[role][name] = write_bam(path, chrom, target)
    return outputs
