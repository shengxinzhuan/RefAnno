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
| `prep_reference.py` | 从参考注释生成 `coding.gff3` 与 `coding.collapsed.gff3`（每基因取 CDS 最长的转录本），供 40_metrics 比对；不喂给任何工具 | 已测，ath chr1 逐 ID 复现既有参考集（12,653 / 7,156）|
| `20_inputs.sh` | 生成 helixer / annevo / braker / miniprot 四套输入 | 模板，三个 de novo 流程命令待 M0 固化 |
| `30_run_tools.sh` | 运行 RefAnno / EVM / Mikado / PASA，命令与版本写入 `CMD.txt` | EVM 已在 ath chr1 验证；Mikado/PASA 命令见下方 M0 记录 |
| `strata_lib.py` / `35_strata.py` | 给参考基因打标签：unique CDS 深度分箱、Iso-seq 支持、输入一致数、串联簇、是否可检验 | 已测 |
| `metrics_lib.py` / `40_metrics.py` | 四级指标 + ORF 完整率 + 分层指标 → `metrics.tsv/json`、`summary.md` | 已测 |
| `60_sensitivity.sh` | 阈值单变量扫描 → `sensitivity.tsv` | 模板 |
| `70_ablation.sh` / `75_ablation_table.py` | baseline + 5 个消融开关 → `ablation.tsv` | 模板 |
| `ablation_lib.py` / `76_ablation_validate_table.py` | 无参考场景：读每个变体的 `summary.json` + `validate/validation_summary.json` → `ablation_validation.tsv` | 已测，wcyl 六变体复算一致 |
| `run_all.sh` | 串起以上步骤 | 模板 |

## 数据规则

1. 参考注释必须早于、且不包含本次所用 Iso-seq（ath 用 TAIR10.1，不用 Araport11），否则是循环验证。
2. 蛋白证据一律来自近缘种（ath → A. lyrata；osa → B. distachyon，M0 可换 O. glaberrima；dme → D. simulans Prin_Dsim_3.1）。
3. 输入集命名只用 `helixer` / `annevo` / `braker` / `miniprot`。`egapx`、`eviann`、`e` 在 `refanno/cli.py` 默认进 trusted 集合，会被无条件保留。
4. 竞品各按官方推荐流程并记录版本与权重文件；EVM 先均匀权重（EVM-uniform），时间允许再做单染色体训练权重（EVM-tuned）。
5. 每个工具额外跑一次 gffcompare 对参考作交叉验证，差异 >2 个百分点须解释，记录到 `results/crosscheck.md`。

### 下载源

`bench/config/*.json` 里每个文件都同时记录：

- `url`：NCBI 原始地址（可复现的权威来源）；
- `mirror_url`：NGDC GWH 镜像地址（`https://download.cncb.ac.cn/assembly/ncbi/...`），实测约 150–250 KB/s。

`00_fetch.py --mirror auto`（默认）优先走镜像，镜像失败自动回退 NCBI；`--mirror source` 强制 NCBI；`--mirror ngdc` 强制镜像（缺失时直接报错）。无论走哪个源，`fetch_manifest.json` 都会记录实际 URL、来源 URL、是否镜像和 sha256。镜像路径由 GWH 基因组页解析得到（ath genomeId 1329/19057，osa 18706/18015，dme 14236/14245），换版本时按同样方式更新。

2026-11-29 对公共读段（SRA）做过区间测速：NCBI ≈ 24 KB/s、ENA `ftp.sra.ebi.ac.uk` ≈ 13–20 KB/s、AWS S3 `sra-pub-run-odp` ≈ 7 KB/s，只有 NGDC GWH 能到 ~190 KB/s，但 GWH 只存基因组装配、不存 SRA 读段。按这个速率 10 GB 读段要 5–10 天，所以 RNA-seq / Iso-seq 不能靠现网现下；`00_fetch.py` 只负责基因组/注释/蛋白这类小文件。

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

没有参考注释（或参考不可信）时，每个变体单独跑一次 `refanno validate`，再用 `76` 汇总：

```bash
for v in baseline no-family-rescue no-splice-scores uniform-source-weights keep-locus-conflicts rank-by-source-weight; do
  python RefAnno.py validate --gff ablation/$v/final.gff3 --weak-gff ablation/$v/weak.gff3 \
    --dropped-gff ablation/$v/dropped.gff3 --genome genome.fa --isoseq iso.bam --outdir ablation/$v/validate
done
python bench/76_ablation_validate_table.py ablation    # → ablation/ablation_validation.tsv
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

## M2 记录（ath chr1 真实输入，2026-11-28）

开始用真实 de novo 预测替换参考注释，并逐工具对比 TAIR10.1 chr1。这一批踩到的坑：

- **ANNEVO 与 numpy 2 不兼容**：`annevo` 环境的 numpy 是 2.2.6，torch 2.1.0 是对 numpy 1.x 编译的，预测阶段在 `outputs.cpu().numpy()` 报 `RuntimeError: Numpy is not available`。不要动原环境，叠加一个 venv 即可：`python -m venv --system-site-packages` 后 `pip install numpy==1.26.4`；`annotation.py` 把 `sys.executable` 传给 `prediction.py`，所以用 venv 的 python 启动即可。chr1（30 Mb，Magnoliopsida 模型，RTX 3060）总耗时 108 s，其中 GPU 预测 49.6 s、解码 39.3 s。
- **ANNEVO chr1 真实指标**（Magnoliopsida 模型，无任何证据）：6,441 mRNA / 6,441 位点；对 TAIR10.1 chr1 外显子级 64.5 / 70.6、内含子级 88.0 / 95.9、内含子链 58.1 / 65.3。
- **miniprot 0.18 的 GFF 带 `##PAF` 注释行**（A. lyrata 蛋白、chr1 139 s、6,758 条 PAF）：EVM 的 `miniprot_GFF_2_EVM_alignment_GFF3.py` 依赖这些行，所以原始 `sets/miniprot.gff3` 保留；但 gffcompare/gffread 会把 `##PAF` 当特征解析并报错，比较前要 `grep -v '^##PAF'` 生成 clean 版本。miniprot 对 chr1：16,969 mRNA / 6,355 位点，外显子级 58.7 / 47.4、内含子级 80.9 / 80.7。
- **Helixer 模型在 Zenodo**（25 MB，`land_plant_v0.3_m_0100.h5`）。`fetch_helixer_models.py` 的 `requests.get` 没有超时，网络抖动时会一直挂着不报错；改用 `curl -L -C - --retry` 下载，模型放到 `<model_path>/land_plant/`，下载完用 `HELIXER_MODEL=...` 传给 `20_inputs.sh`。手动指定模型时还要给 `--subsequence-length 21384`（land_plant 模型的标准子序列长度），否则 Helixer 直接断言失败；另外 0.3.x 的末端后处理需要 `helixer_post_bin`（HelixerPost 仓库，本机已编译在 `/public/home/senior007/biosoft/HelixerPost/target/release/`），必须把该目录加进 `PATH`；该二进制没有 rpath，运行时若报 `libhdf5.so.310: cannot open shared object file`，再补 `LD_LIBRARY_PATH=$HELIXER_ENV/lib`。
- **PASA 的 FASTA 头不能二次加 `>`**：用 awk 简化头部时写成 `print ">"$1` 会把 `>NC_...` 变成 `>>NC_...`，gmap 于是把整个转录本集当成一条序列，stage1 只验证 1 条、stage2 输出 0 字节。正确写法是 `print ">" substr($1,2)`（已在 `30_run_tools.sh` 修正并重跑）。
- **消融矩阵（wcyl，6 变体）**：baseline final 30,807 / weak 123 / 备选 847，Iso-seq exact 0.599、支持率 0.807；`keep-locus-conflicts` 涨到 57,601 个基因但 exact 只有 0.336（过滤器主要在丢"有覆盖、结构错"的重复座位）；`no-family-rescue` 只把 weak 从 123 清零；`no-splice-scores` 影响 47 个基因；`rank-by-source-weight` 基因 -435、备选转录本 +177。`refanno validate` 对每个变体都可独立复算，不需要参考注释。汇总脚本补齐为 `76_ablation_validate_table.py`（读 `summary.json` + `validate/validation_summary.json`，输出 `ablation_validation.tsv`，含相对 baseline 的差值与 final 规模变化），六变体复算数字与手工统计一致。
- **三套真实输入下的 chr1 对比**（TAIR10.1 chr1 为参考，指标为 外显子 Sen/Prec）：Helixer 78.5/76.9、Mikado 78.0/76.8、PASA 79.0/70.8（转录本 9,102、位点 7,073）、EVM 63.7/69.8、RefAnno 62.3/68.4（6,821 基因）。RefAnno 在没有转录组时低于最强单套输入：`unique_no_evidence` 丢掉 3,041 条单套注释、代表选择被 `protein_coverage` 主导（6,499/6,821），这是"纯蛋白证据"场景的已知边界，论文里单独成节；有 RNA 证据时（wcyl）才体现增益。详见 `tmpdir/refanno_paper_plan/细则_T1-T10.md` 第四批。
- **`20_inputs.sh` 可按需选集**：`INPUT_SETS=helixer,miniprot` 可跳过不存在的流程（osa 没有 ANNEVO 单子叶模型，`saved_model/` 只有 Magnoliopsida 等 6 个模型）；`HELIXER_EXTRA` 透传手动模型需要的 `--subsequence-length 21384`。
- **`30_run_tools.sh` 改为动态输入集**：只统计实际存在的 `sets/{helixer,annevo,braker,miniprot}.gff3`，至少两套才跑；RefAnno 一律用 `python RefAnno.py`（`REFANNO_PYTHON` 可覆盖）而不是 PATH 里可能过期的 `refanno` 入口；Mikado `configure --gff` 只接受**逗号分隔的一个参数**，不能重复 `--gff`；EVM 的 gene predictions 只取 de novo 集合，miniprot 只作蛋白比对。

## M2 记录（匹配统计修正，2026-11-30）

- **`matching.py` 合并统计的 bug**：`gene_relations` 里"参考基因终点早于预测起点"的分支写成了 `if end < blocks[0][0] or blocks_cover(...)`，于是预测基因会把 k-mer 窗口内所有**上游**参考基因也算作"被覆盖"。窗口通常很短，小基因组上看不出来；换到基因稀疏、存在长参考基因的物种后，单个工具会报出与自身基因数同量级的 merge，明显不合理。修成先 `continue` 再判覆盖，merge 数回到个位数到十几。该统计只影响 merges/splits 两列，基因/转录本/外显子/内含子指标不受影响。回归测试 `tests/test_matching.py::GeneRelationTests`（构造一个长参考基因把上游基因拉进窗口，修前失败、修后通过）。

## M0 待办

- [x] 装 EVM / Mikado / PASA（bioconda），在 ath 单条染色体跑通
- [ ] 填 SRA run（ath/osa/dme 二代 ≥2 组织、Iso-seq），确认 reads 数与组织。**阻塞于网络**：见"下载源"实测速率，10 GB 级读段集按现速需 5–10 天；候选集已筛出（ath：短读 PRJNA997595/PRJNA850034 等 ≥20M read pairs、1.5–2.8 GB/run；Iso-seq SRR10736514 3.1 GB、PRJDB12660 WT 两个 run），待定"整跑 / 截断 FASTA 随机子采样（chr1 基准够用）/ 外部高速通道"三条路线之一
- [x] dme 近缘蛋白（D. simulans Prin_Dsim_3.1, GCF_016746395.2）
- [x] 用真实三套 de novo 输入（ANNEVO/Helixer/miniprot）重跑 EVM/Mikado/PASA
- [x] PASA `-A` 多来源合并写法在真实输入上复验（`prep_evm.py --no-collapse` 拼三套）

