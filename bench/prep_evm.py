#!/usr/bin/env python3
"""把 de novo 注释整理成 EVM 可用的 gene predictions。

EVM 不处理 isoform，且不同来源的 ID 会冲突，所以需要：
1. 每个基因只保留 CDS 总长最长的一条转录本（--collapse，默认开）；
2. source 列改成来源标签；
3. ID/Parent 加 "<label>:" 前缀，拼多套注释时不冲突。

支持 GFF3 与 GTF（braker3 输出 GTF）。

用法：
  python bench/prep_evm.py --gff helixer=sets/helixer.gff3 --gff braker=sets/braker.gtf \
      --out evm/prep/gene_predictions.gff3
"""
import argparse
import sys
from collections import defaultdict


def parse_attrs(field):
    if "=" in field and " " not in field.split(";")[0]:
        return dict(kv.split("=", 1) for kv in field.split(";") if "=" in kv)
    attrs = {}
    for kv in field.split(";"):
        kv = kv.strip()
        if not kv or " " not in kv:
            continue
        key, val = kv.split(" ", 1)
        attrs[key] = val.strip('"')
    return attrs


def load_gff3(path):
    genes, tx = {}, {}
    children = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = parse_attrs(f[8])
            t = f[2]
            if t == "gene":
                genes[a["ID"]] = f
            elif t in ("mRNA", "transcript"):
                tx[a["ID"]] = (f, a.get("Parent", ""))
            elif t in ("exon", "CDS"):
                for p in a.get("Parent", "").split(","):
                    children[p].append(f)
    return genes, tx, children


def load_gtf(path):
    genes, tx = {}, {}
    children = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = parse_attrs(f[8])
            gid, tid = a.get("gene_id"), a.get("transcript_id")
            if not gid:
                continue
            if gid not in genes:
                genes[gid] = [f[0], "x", "gene", f[3], f[4], f[5], f[6], f[7], f"ID={gid}"]
            else:
                genes[gid][3] = min(int(genes[gid][3]), int(f[3]))
                genes[gid][4] = max(int(genes[gid][4]), int(f[4]))
            if tid and tid not in tx:
                tx[tid] = ([f[0], "x", "mRNA", f[3], f[4], f[5], f[6], f[7],
                            f"ID={tid};Parent={gid}"], gid)
            elif tid:
                tx[tid][0][3] = min(int(tx[tid][0][3]), int(f[3]))
                tx[tid][0][4] = max(int(tx[tid][0][4]), int(f[4]))
            if tid and f[2] in ("exon", "CDS"):
                children[tid].append([f[0], "x", f[2], f[3], f[4], f[5], f[6], f[7], f"Parent={tid}"])
    for gid in genes:
        genes[gid][3], genes[gid][4] = str(genes[gid][3]), str(genes[gid][4])
    for tid in tx:
        tx[tid][0][3], tx[tid][0][4] = str(tx[tid][0][3]), str(tx[tid][0][4])
    return genes, tx, children


def cds_len(features):
    total = 0
    for f in features:
        if f[2] == "CDS":
            total += int(f[4]) - int(f[3]) + 1
    return total


def prep_one(label, path, collapse):
    genes, tx, children = (load_gtf(path) if path.endswith(".gtf") else load_gff3(path))
    tx2gene = {}
    for tid, (row, parent) in tx.items():
        gene = parent or row[8]
        tx2gene[tid] = gene
    keep = set(tx)
    if collapse:
        best = {}
        for tid, gene in tx2gene.items():
            score = cds_len(children.get(tid, []))
            if gene not in best or score > best[gene][1]:
                best[gene] = (tid, score)
        keep = {tid for tid, _ in best.values()}
    kept_genes = {tx2gene[t] for t in keep}
    out = []

    def rename(attrs, extra=""):
        a = parse_attrs(attrs)
        if a.get("ID"):
            a["ID"] = f"{label}:{a['ID']}"
        if a.get("Parent"):
            a["Parent"] = ",".join(f"{label}:{p}" for p in a["Parent"].split(","))
        body = ";".join(f"{k}={v}" for k, v in a.items())
        return body + extra

    for gid, row in genes.items():
        if gid not in kept_genes:
            continue
        gr = list(row)
        gr[8] = rename(gr[8])
        out.append(gr)
        for tid in keep:
            if tx2gene[tid] != gid:
                continue
            tr = list(tx[tid][0])
            tr[8] = rename(tr[8])
            out.append(tr)
            for f in children.get(tid, []):
                fr = list(f)
                fr[8] = rename(fr[8])
                out.append(fr)
    for f in out:
        f[1] = label
        f[2] = {"transcript": "mRNA"}.get(f[2], f[2])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gff", action="append", required=True, metavar="LABEL=PATH")
    ap.add_argument("--out", required=True)
    ap.add_argument("--no-collapse", action="store_true")
    args = ap.parse_args()
    rows = []
    for item in args.gff:
        if "=" not in item:
            sys.exit(f"--gff expects LABEL=PATH, got {item}")
        label, path = item.split("=", 1)
        part = prep_one(label, path, not args.no_collapse)
        print(f"{label}: {sum(1 for r in part if r[2]=='gene')} genes, "
              f"{sum(1 for r in part if r[2]=='mRNA')} transcripts", file=sys.stderr)
        rows.extend(part)
    with open(args.out, "w") as out:
        out.write("##gff-version 3\n")
        for f in rows:
            out.write("\t".join(f[:8]) + "\t" + f[8] + "\n")


if __name__ == "__main__":
    main()
