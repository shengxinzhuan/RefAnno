#!/usr/bin/env python3
"""计算基准指标：python bench/40_metrics.py --species ath --reference ref.gff3 --genome g.fa
--pred refanno=out/refanno.gff3 --pred evm=out/evm.gff3 ... [--strata strata.tsv] --outdir bench/results/ath"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.metrics_lib import evaluate, write_outputs  # noqa: E402
from bench.strata_lib import load_strata  # noqa: E402
from refanno.evidence import Genome, parse_gff  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--species", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--genome", help="提供时统计各工具输出的 ORF 完整率")
    parser.add_argument("--pred", action="append", required=True, metavar="TOOL=GFF")
    parser.add_argument("--strata", help="35_strata.py 输出的 strata.tsv")
    parser.add_argument("--single-exon-overlap", type=float, default=0.8)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()
    reference = parse_gff(args.reference, "reference")
    predictions = {}
    for spec in args.pred:
        tool, path = spec.split("=", 1)
        predictions[tool] = parse_gff(path, tool)
    genome = Genome(args.genome) if args.genome else None
    strata = load_strata(args.strata) if args.strata else None
    result = evaluate(reference, predictions, genome=genome, strata=strata,
                      single_exon_overlap=args.single_exon_overlap)
    rows = write_outputs(args.outdir, args.species, result)
    print(f"wrote {args.outdir}/metrics.tsv ({len(rows)} rows)")


if __name__ == "__main__":
    main()
