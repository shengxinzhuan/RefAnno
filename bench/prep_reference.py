#!/usr/bin/env python3
"""从参考注释生成评测用参考集：python bench/prep_reference.py --annotation annotation.gff3 --out-dir bench/data/ath_chr1
输出 coding.gff3（只保留带 CDS 的转录本及其 gene/exon/CDS）与 coding.collapsed.gff3
（每基因保留 CDS 总长最长的一条转录本）。参考集不喂给任何工具，只用于 40_metrics.py 比对。"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))


def read_lines(path):
    with open(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9:
                continue
            attrs = {}
            for field in cols[8].split(";"):
                if "=" in field:
                    key, value = field.split("=", 1)
                    attrs[key.strip()] = value.strip()
            yield cols, attrs


def load(annotation):
    genes, transcripts, children, order = {}, {}, defaultdict(list), []
    for cols, attrs in read_lines(annotation):
        kind = cols[2]
        if kind == "gene":
            genes[attrs["ID"]] = cols
            order.append(("gene", attrs["ID"]))
        elif kind in ("mRNA", "transcript"):
            transcripts[attrs["ID"]] = (cols, attrs)
            order.append(("mRNA", attrs["ID"]))
        else:
            parent = attrs.get("Parent")
            if parent:
                children[parent].append(cols)
    return genes, transcripts, children, order


def cds_length(cols_list):
    return sum(int(cols[4]) - int(cols[3]) + 1 for cols in cols_list if cols[2] == "CDS")


def write_subset(path, genes, transcripts, children, keep, order):
    kept_by_gene = defaultdict(list)
    for tid in keep:
        kept_by_gene[transcripts[tid][1].get("Parent")].append(tid)
    with open(path, "w") as out:
        out.write("##gff-version 3\n")
        for kind, ident in order:
            if kind == "gene":
                if ident in genes and kept_by_gene.get(ident):
                    out.write("\t".join(genes[ident]) + "\n")
            elif ident in keep:
                out.write("\t".join(transcripts[ident][0]) + "\n")
                for child in children[ident]:
                    out.write("\t".join(child) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--out-dir", required=True)
    args = parser.parse_args()
    genes, transcripts, children, order = load(args.annotation)
    coding = {}
    for tid in transcripts:
        length = cds_length(children.get(tid, []))
        if length > 0:
            coding[tid] = length
    best = {}
    for tid, length in coding.items():
        gene = transcripts[tid][1].get("Parent")
        if gene not in best or length > coding[best[gene]]:
            best[gene] = tid
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    write_subset(out_dir / "coding.gff3", genes, transcripts, children, coding, order)
    write_subset(out_dir / "coding.collapsed.gff3", genes, transcripts, children, set(best.values()), order)
    print(f"coding transcripts {len(coding)} / genes {len(best)} -> {out_dir}")


if __name__ == "__main__":
    main()
