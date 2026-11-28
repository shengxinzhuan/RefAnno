#!/usr/bin/env python3
"""给参考基因打难度标签：python bench/35_strata.py --reference ref.gff3 --set helixer=h.gff3 ... --genome g.fa
[--bam rna.bam ...] [--isoseq iso.bam ...] --out bench/results/<code>/strata.tsv"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.strata_lib import build_strata, write_strata  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--set", action="append", default=[], metavar="NAME=GFF", help="输入注释集合，可多次")
    parser.add_argument("--genome", required=True)
    parser.add_argument("--bam", action="append", default=[])
    parser.add_argument("--isoseq", action="append", default=[])
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    inputs = {}
    for spec in args.set:
        name, path = spec.split("=", 1)
        inputs[name] = path
    rows = build_strata(args.reference, inputs, args.genome, args.bam, args.isoseq)
    write_strata(args.out, rows)
    print(f"wrote {args.out}: {len(rows)} reference genes")


if __name__ == "__main__":
    main()
