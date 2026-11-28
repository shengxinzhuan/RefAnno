#!/usr/bin/env python3
"""下载参考数据：python bench/00_fetch.py bench/config/ath.json [--outdir bench/data/ath]"""
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.fetch_lib import download, load_config  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("config")
    parser.add_argument("--outdir")
    parser.add_argument("--mirror", choices=["auto", "source", "ngdc"], default="auto",
                        help="auto: 有 mirror_url 时走镜像（默认）；source: 强制原始 NCBI 地址；ngdc: 强制 NGDC 镜像")
    args = parser.parse_args()
    config = load_config(args.config)
    outdir = args.outdir or str(Path(__file__).resolve().parents[1] / "data" / config["code"])
    manifest = download(config, outdir, mirror=args.mirror)
    print(f"{len(manifest)} files in {outdir}")
    for name, record in manifest.items():
        print(f"  {name}\t{record['bytes']:,} bytes\t{record['sha256'][:12]}")
    if config.get("sra"):
        print("SRA runs need sra-tools (prefetch + fasterq-dump); see bench/README.md")


if __name__ == "__main__":
    main()
