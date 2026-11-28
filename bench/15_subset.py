#!/usr/bin/env python3
"""抽取单染色体子集：python bench/15_subset.py --genome genome.fa --annotation annotation.gff3 --chrom chr1
--out bench/data/ath_chr1 [--bam rna.bam ...] [--isoseq iso.bam ...]"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.subset_lib import subset  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--annotation", required=True)
    parser.add_argument("--chrom", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--bam", action="append", default=[])
    parser.add_argument("--isoseq", action="append", default=[])
    args = parser.parse_args()
    result = subset(args.genome, args.annotation, args.chrom, args.out, args.bam, args.isoseq)
    print(f"{args.chrom}: {result['gff_lines']} GFF lines, "
          f"{sum(result['bam'].values())} short reads, {sum(result['isoseq'].values())} Iso-seq reads -> {args.out}")


if __name__ == "__main__":
    main()
