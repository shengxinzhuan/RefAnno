#!/usr/bin/env python3
"""汇总消融矩阵的无参考校验结果：python bench/76_ablation_validate_table.py <root> [variant ...]
读 <root>/<variant>/{summary.json,validate/validation_summary.json}，输出 <root>/ablation_validation.tsv。"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.ablation_lib import collect, variant_names, write  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("root", help="消融根目录，每个子目录一个变体")
    parser.add_argument("variants", nargs="*", help="变体名；缺省扫描 <root>/*/summary.json")
    parser.add_argument("--baseline", default="baseline", help="作为差值的基准变体（默认 baseline）")
    args = parser.parse_args()
    names = args.variants or variant_names(args.root, args.baseline)
    rows = collect(args.root, names, args.baseline)
    path = write(args.root, rows)
    print(f"wrote {path} ({len(rows)} rows)")


if __name__ == "__main__":
    main()
