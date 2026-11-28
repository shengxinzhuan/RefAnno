# bench/ — 基准评测

同一输入下对比 RefAnno / EVM / Mikado / PASA（可选 TSEBRA），在有可信参考的物种上输出基因、转录本、外显子、内含子四级指标，并按"难度"分层；同时承载消融矩阵与参数敏感度。匹配口径与 `refanno calibrate` 完全一致（`refanno/matching.py`）。

## 目录

| 文件 | 作用 | 状态 |
|---|---|---|
| `config/<code>.json` | 物种配置：参考基因组/注释/近缘蛋白的 NCBI 原址（`url`）与 NGDC 镜像址（`mirror_url`）、SRA 说明 | ath/osa/dme 参考文件 URL 已核实（2026-11-28），SRA run 待填 |
| `fetch_lib.py` / `00_fetch.py` | 下载并记录 URL + sha256，重复运行自动跳过；`--mirror auto/source/ngdc` 选择下载源，镜像失败自动回退 NCBI | 已测 |
| `prep_evm.py` | 把 de novo GFF3/GTF 整理成 EVM 输入：每基因保留最长 CDS 转录本、source 改为来源标签、ID 加前缀 | 已测，ath chr1 实际数据验证 |
| `10_align.sh` | STAR 两遍比对 + minimap2 Iso-seq，参数与主 README 一致 | 模板，M0 在真实数据上验证 |
| `subset_lib.py` / `15_subset.py` | 抽单染色体子集（基因组、注释、BAM），供竞品工具快速试跑 | 已测 |
| `20_inputs.sh` | 生成 helixer / annevo / braker / miniprot 四套输入 | 模板，三个 de novo 流程命令待 M0 固化 |
| `30_run_tools.sh` | 运行 RefAnno / EVM / Mikado / PASA，命令与版本写入 `CMD.txt` | EVM 已在 ath chr1 验证；Mikado/PASA 命令见下方 M0 记录 |
| `strata_lib.py` / `35_strata.py` | 给参考基因打标签：unique CDS 深度分箱、Iso-seq 支持、输入一致数、串联簇、是否可检验 | 已测 |
| `metrics_lib.py` / `40_metrics.py` | 四级指标 + ORF 完整率 + 分层指标 → `metrics.tsv/json`、`summary.md` | 已测 |
| `60_sensitivity.sh` | 阈值单变量扫描 → `sensitivity.tsv` | 模板 |
| `70_ablation.sh` / `75_ablation_table.py` | baseline + 5 个消融开关 → `ablation.tsv` | 模板 |
| `run_all.sh` | 串起以上步骤 | 模板 |

## 数据规则

1. 参考注释必须早于、且不包含本次所用 Iso-seq（ath 用 TAIR10.1，不用 Araport11），否则是循环验证。
2. 蛋白证据一律来自近缘种（ath → A. lyrata；osa → B. distachyon，M0 可换 O. glaberrima；dme → D. simulans Prin_Dsim_3.1）。
3. 输入集命名只用 `helixer` / `annevo` / `braker` / `miniprot`。`egapx`、`eviann`、`e` 在 `refanno/cli.py` 默认进 trusted 集合，会被无条件保留。
4. 竞品各按官方推荐流程并记录版本与权重文件；EVM 先均匀权重（EVM-uniform），时间允许再做单染色体训练权重（EVM-tuned）。
5. 每个工具额外跑一次 gffcompare 对参考作交叉验证，差异 >2 个百分点须解释，记录到 `results/crosscheck.md`。

### 下载源

NCBI 在国内常只有 20–30 KB/s，三个物种的基因组要下很久。`bench/config/*.json` 里每个文件都同时记录：

- `url`：NCBI 原始地址（可复现的权威来源）；
- `mirror_url`：NGDC GWH 镜像地址（`https://download.cncb.ac.cn/assembly/ncbi/...`），实测约 150–250 KB/s。

`00_fetch.py --mirror auto`（默认）优先走镜像，镜像失败自动回退 NCBI；`--mirror source` 强制 NCBI；`--mirror ngdc` 强制镜像（缺失时直接报错）。无论走哪个源，`fetch_manifest.json` 都会记录实际 URL、来源 URL、是否镜像和 sha256。镜像路径由 GWH 基因组页解析得到（ath genomeId 1329/19057，osa 18706/18015，dme 14236/14245），换版本时按同样方式更新。

## 运行

```bash
python bench/00_fetch.py bench/config/ath.json            # 下载参考数据
bash  bench/10_align.sh bench/data/ath 32                 # STAR / minimap2
bash  bench/20_inputs.sh bench/data/ath 32                # 四套输入
bash  bench/30_run_tools.sh bench/data/ath bench/results/ath/tools 32 refanno evm mikado pasa
python bench/35_strata.py --reference bench/data/ath/annotation.gff3 --genome bench/data/ath/genome.fa \
  --set helixer=bench/data/ath/sets/helixer.gff3 ... --bam ... --isoseq ... --out bench/results/ath/strata.tsv
python bench/40_metrics.py --species ath --reference bench/data/ath/annotation.gff3 --genome bench/data/ath/genome.fa \
  --strata bench/results/ath/strata.tsv --pred refanno=.../refanno.gff3 --pred evm=.../evm.gff3 --outdir bench/results/ath
# 或一键
bash bench/run_all.sh ath 32
```

消融与敏感度（`REFANNO_CMD` 为不含 `--outdir` 的 baseline 命令）：

```bash
REFANNO_CMD="refanno --set helixer=... --set annevo=... --set braker=... --genome ... --bam ... --isoseq ... --proteins ... --minisplice ... --utr-consensus" \
  bash bench/70_ablation.sh bench/results/ath/ablation bench/data/ath/annotation.gff3 bench/data/ath/genome.fa
REFANNO_CMD="..." bash bench/60_sensitivity.sh bench/results/ath/sensitivity bench/data/ath/annotation.gff3 bench/data/ath/genome.fa
```

## 指标定义

- 转录本匹配：同 chrom + strand，CDS 内含子链完全相同为 `exact`；预测链是参考链子集为 `contained`；单外显子按 CDS 互覆 ≥0.8。
- 基因级：参考基因任一转录本被匹配 = TP；预测基因无匹配 = FP。合并 = 一个预测基因 CDS 覆盖 ≥2 个参考基因各 ≥50%；拆分 = 一个参考基因被 ≥2 个预测基因各覆盖 ≥50% 且无 exact 匹配。
- 外显子 / 内含子级：精确坐标集合交集。
- 分层：`depth_bin`（0 / (0,5] / (5,20] / >20 unique CDS 深度）、`agreement`（输入集合中含相同链的套数）、`tandem`（参考基因处于串联/重复簇）、`expressed`（深度 >0 或有 Iso-seq）。

## M0 记录（ath chr1，2026-11-28）

已在 `refanno_bench` 环境（Mikado 2.3.4 / EVM 2.1.0 / PASA 2.5.3 / StringTie 2.1.7 / STAR 2.7.10b）跑通 EVM、Mikado、PASA，命令固化在 `30_run_tools.sh`。踩到并已处理的坑：

- **EVM 不处理 isoform**：参考注释 12,653 个 mRNA 喂进去会让 5 Mb 分区跑 15 分钟还停在 0.3%。必须先用 `prep_evm.py --collapse` 折成每基因一条（7,156 条），3 Mb 分区、8 进程，chr1 约 50 分钟。EVM 2.1.0 的 2.x 分支用 perl `partition_EVM_inputs.pl` / `recombine_EVM_partial_outputs.pl`，旧 python 脚本已移除；`write_EVM_commands.pl` 要求 weights 等用**绝对路径**；最终 GFF3 在 `partitions/<chrom>/evm.out.gff3`。
- **Mikado `configure` 的 `out` 是第一个位置参数**，输入 GFF 必须用 `--gff`；把 GFF 写成位置参数会让它被 `FileType('w')` 打开并**清空**。`prepare`/`serialise`/`pick` 用 `--json-conf`。TransDecoder 子脚本在 `$ENV/opt/transdecoder/util/`。
- **Mikado 与 pandas 2.x 不兼容**：`serialise` 在 `pandas.read_sql_table` 报 `'Engine' object has no attribute 'cursor'`。把 pandas 降到 1.5.3（numpy 1.26）即可，`pip install pandas==1.5.3` 比 mamba 解依赖快得多。
- **PASA 是 SQLite 模式**（`DBI_DRIVER` 非 mysql 时默认 SQLite，`DBD::SQLite` 已随包）；`PASAHOME` 由 conda activate 脚本导出，必须经 `conda/mamba run` 激活后运行。基因组与转录本 FASTA 的头部要**只留 accession**（去掉描述）。流程分两段：`-C -R` 建库+比对组装（`--ALIGNERS gmap`），再 `-A -L --annots` 做注释比较（**第一次必须带 `-L` 把注释装进库**，否则 comparer 只走 "no version of the annotation" 分支，输出 0 字节），输出 `*.gene_structures_post_PASA_updates.*.gff3`。另注意 2.5.3 的 `Nuc_translator.pm` 有 bug：`--GENETIC_CODE universal` 会触发 "code universal is not recognized"，不传该参数即可（默认就是 universal）。
- EVM chr1 冒烟指标（以参考注释为唯一 gene prediction 输入，仅验证管线）：6,946 基因，内含子级 Sen 93.4 / Prec 100.0，转录本级 Sen 68.5 / Prec 70.6。Mikado 7,247 mRNA / 6,715 位点，外显子级 96.1 / 95.0、碱基级 96.9 / 98.5。PASA stage1 793 s、stage2 约 27 min，7,151 mRNA / 7,056 位点，外显子级 99.7 / 99.8、内含子级 100.0 / 100.0。三者都以参考注释为输入，指标只能说明管线通了，不能当评测结论；真实评测要换成三套 de novo 输入。

## M0 待办

- [x] 装 EVM / Mikado / PASA（bioconda），在 ath 单条染色体跑通
- [ ] 填 SRA run（ath/osa/dme 二代 ≥2 组织、Iso-seq），确认 reads 数与组织
- [x] dme 近缘蛋白（D. simulans Prin_Dsim_3.1, GCF_016746395.2）
- [ ] 用真实三套 de novo 输入重跑 EVM/Mikado/PASA，替换冒烟用的参考注释
- [ ] PASA `-A` 多来源合并写法在真实输入上复验（当前用 `prep_evm.py --no-collapse` 拼三套）

