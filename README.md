**语言切换：** [中文](README.md) | [English](README_EN.md)

# RefAnno：多源基因结构整合与代表转录本精修工具

> **一句话看懂它是干什么的**：RefAnno 把多套预测出来的候选基因注释（GFF3/GTF）放在一起，结合二代 RNA-seq、近缘蛋白和可选的 Iso-seq，按证据门控逐链筛选、整合和排序，输出一套结构可靠、证据可查的**完整蛋白编码基因集**（主结果 `final.gff3`），并为每颗基因标注保留原因与代表选择依据。它只做整合与精修，**不凭空创造新基因**。

**它特别适合你，如果：**
- 手头有好几套注释（比如 ANNEVO、Helixer、Tiberius、BRAKER、EGAPx、EviAnn、miniprot……），互相之间对不上，不知道留哪套；
- 不想用“黑箱打分”或“谁票多谁赢”来拼注释，而是希望每颗基因为什么留下、为什么选这条转录本，都能查得到证据；
- 想把自动整合和 **人工审校（如 GSAman）** 接起来：机器先筛出该看的风险位点，人只改该改的，改完再并回自动结果。

**三条底线：**
1. **绝不凭空造基因**：输出的每一颗基因都来自你的输入候选模型；绝不把不相关的片段拼成新基因。
2. **不靠“长就是好”**：代表选择**不给外显子数多、UTR 长、CDS 长加分**，优先看真实证据。
3. **同源蛋白只用来“留”和“排”，不替错链作证**：蛋白比对支持保留和排序，但绝不会为错误的内含子剪接位点背书。

---

## ⚠️ 1.5.0 重要更新：跑完到底看哪个文件？

在 1.4.x 里，想看全部保留结果得同时打开 `final.gff3` 和 `weak.gff3` 两个文件，用起来不方便。从 **v1.5.0** 起，默认主结果 **`final.gff3` 统一存放全部保留基因**（高置信层 + 弱支持层），拿到手就能直接做下游分析；想单独用更严格的高置信子集，再取 `high_confidence.gff3` 即可。

| 文件 | 里面装的是什么 | 什么时候用它 |
|---|---|---|
| **`final.gff3`** | **全部保留基因（高置信 + 弱支持合并）** | **首选主结果**：下游分析、与竞品对比、论文级评测都直接用它 |
| `high_confidence.gff3` | 仅**高置信**子集（有独立直接证据或多源链共识） | 你想要“最稳、宁缺毋滥”的子集时用它（= 1.4.x 旧版的 `final.gff3`） |
| `weak.gff3` | 仅**弱支持**子集（仅凭家族间接证据、可信来源单独保留等） | 想单独查看或额外核查这些基因时用它 |
| `final.proteins.faa` | `final.gff3` 全部转录本翻译的蛋白 | 对应主结果的蛋白序列 |
| `high_confidence.proteins.faa` / `weak.proteins.faa` | 两个子集各自的蛋白序列 | 对应子集使用 |

**老用户升级一句话对照（1.4.x → 1.5.0）：**
- 以前你只想要高置信结果、直接读 `final.gff3` → 现在改读 **`high_confidence.gff3`** 即可（还是原来的那批基因，只多了 `annotation_tier` 标签）。
- 以前你要把 `final.gff3` 和 `weak.gff3` 两个文件合起来才凑齐全部结果 → 现在**直接读一份 `final.gff3` 就行**，不用自己合并了。
- `weak.gff3` 含义不变，两个子集互不重叠、加起来正好等于 `final.gff3`。

**怎么在 GFF 里自己筛？** 每个基因（`gene` 行）都写了 `annotation_tier` 标签：
- `annotation_tier=high_confidence`：高置信；
- `annotation_tier=weak`：弱支持。
筛选子集时按 `gene` 行标签及其下属转录本过滤即可，或者直接读现成的 `high_confidence.gff3` / `weak.gff3` 更省事。

---

## 安装

### 方式一：Conda + pip（推荐，两分钟）

```bash
conda env create -f environment.yml
conda activate refanno
python -m pip install --no-deps .
refanno --version    # 应显示 RefAnno 1.5.0
```

环境自带 Python、`pysam` 和 `miniprot`；最后一步加 `--no-deps` 是为了不让 pip 重复装 Conda 已经管好的依赖。不想装包也可以在源码目录直接跑 `python3 RefAnno.py` 或 `python3 -m refanno`，完全等价。

### 方式二：Docker 容器

```bash
docker pull ghcr.io/shengxinzhuan/refanno:1.5.0
docker run --rm -v "$PWD":/data -w /data ghcr.io/shengxinzhuan/refanno:1.5.0 --version
```

### 依赖清单
- Python ≥ 3.8、`pysam`；
- `miniprot`（给了 `--proteins` 蛋白 FASTA 时自动调它比对）；
- 可选：`minisplice`（剪接位点序列校验，需自己编译，见下文）。

---

## 快速上手：3 步跑起来

### 场景 A：常规情况（有 RNA-seq，推荐默认跑法）

你只要准备 4 样东西：**多套候选 GFF、基因组 FASTA、二代 RNA-seq BAM、近缘物种蛋白 FASTA**。

```bash
refanno \
  --set annevo=ANNEVO.gff3 \
  --set helixer=Helixer.gff3 \
  --set egapx=EGAPx.gff3 \
  --set miniprot=miniprot.gff3 \
  --genome genome.fa \
  --bam RNA.sorted.bam \
  --proteins close_relative_proteins.faa \
  --threads 16 \
  --outdir RefAnno_out
```

- `--set` 和 `--bam` 都能写多次，多套 BAM 的证据自动合并计算。
- BAM 用**坐标排序后的比对文件**即可，RefAnno 自动提 junction 和 CDS 深度，不需要你先准备 junction 表。
- 蛋白 FASTA 也不用先比对，程序自动调 `miniprot`（结果按指纹缓存，换输入自动重跑）。

跑完先打开 **`RefAnno_out/qc_report.html`**（浏览器直接看，不用联网），主结果拿 **`RefAnno_out/final.gff3`**。

### 场景 B：没有 RNA-seq（纯预测 + 同源蛋白整合）

不加 `--bam` 就能跑：

```bash
refanno \
  --set A=A.gff3 --set B=B.gff3 --set C=C.gff3 \
  --genome genome.fa \
  --proteins close_relative_proteins.faa \
  --threads 16 \
  --outdir RefAnno_out
```

- Iso-seq 是**可选加分项，不是前提**：有全长转录本时加 `--isoseq isoseq.bam`（可选再加 `--utr-consensus` 修 UTR，CDS 不动）。
- 没有 RNA 又想给剪接位点做一道序列校验，可另配 `--minisplice`（见下文“可选增强”）。

### 场景 C：结果想接人工审校（GSAman）再改一轮

RefAnno 和 [GSAman](https://github.com/CJ-Chen/GSAman)（本地化、所见即所得的基因结构人工校准工具）已经打通双向衔接：**RefAnno 先帮你挑出“最值得人看”的位点，人只改这些位点，改完再导回 RefAnno。**

**第一步：RefAnno → GSAman（一键导入人工编辑）**

```bash
cp RefAnno_out/final.gff3 RefAnno_out/final.gsaman.gff3
```
1. 把 `final.gsaman.gff3` 导入 GSAman（GSAman 靠 `.gsaman` 后缀识别可编辑模式）；
2. 同时载入基因组 FASTA、这次用的 RNA-seq BAM；
3. 载入 **`curation_sites.bed`** —— 这是你的**人工任务清单**：只列需要复查的基因，已按风险从高到低排好序，名字里写明首要问题（如 `internal_stop`、`homology_only`），从上往下逐个跳转改就行；
4. 可选再拖入 `supporting_junctions.bed`（看真实剪接位点支持）和 `gene_confidence.bed`（按证据等级上色的全局底色轨道）。

颜色一眼看懂：`红` = 含内部终止子（最先看）；`绿` = Iso-seq 精确支持或二代完整支持且无复查标记；`黄` = 二代部分支持；`橙` = 仅凭同源蛋白或家族间接证据保留。分数是 0–1000 置信度（证据等级基础分 900/800/550/400/300/200，每个不支持 junction 扣 30、每个复查标记扣 50，内部终止子直接压到 50）。

**第二步：GSAman → RefAnno（人工改完回导合并）**

在 GSAman 里改完导出 GFF3（例如 `curated.gff3`），作为一个输入集重新喂回 RefAnno，跟其他自动预测一起跑链共识精修：

```bash
refanno --set curated=curated.gff3 --set annevo=ANNEVO.gff3 --set egapx=EGAPx.gff3 \
  --genome genome.fa --proteins close_relative_proteins.faa \
  --trusted-set curated --threads 16 --outdir RefAnno_out_v2
```

加上 `--trusted-set curated` 表示这个人工校准集的单源模型允许直接保留；**它只影响“留不留”，在代表排序时依然压不过有直接 RNA/蛋白实验证据的模型**。不想给特殊保留待遇就不加 `--trusted-set`，按普通输入集参与裁决。

---

## RefAnno 是怎么帮你做决定的（三分钟看懂原理）

RefAnno 不打“一锅端”的总分，而是分三步把问题拆开回答：

### 第 1 步：这个模型的结构可不可信？（只标记，不乱杀）
逐个 CDS 内含子核对证据：
- 二代 BAM 里 unique reads ≥ `--min-sj`（默认 3），或 Iso-seq 分子数 ≥ `--min-isoform-molecules`（默认 2），这个 junction 算有支持；
- 用 `structure_status` 标出状态：`exact_isoseq`（Iso-seq 完整链达标）、`supported`（全部 CDS junction 有支持）、`sequence_supported`（无 RNA 时剪接位点序列分达标）、`partial`（部分支持）、`unsupported`（有 RNA 但没支持上）、`untested`（没 RNA 可评）。

**关键原则**：结构状态主要用来给代表排序，**不会因为结构标了 `partial` 就单独把基因删掉**——它还可能靠多源一致或蛋白证据留下来。

### 第 2 步：这个基因该不该留？（明确证据门控）
满足下面**任意一条**就保留：
1. **多源一致**：完全相同的 CDS 内含子链得到 **≥2 套**输入支持；
2. **RNA 证据门控**：单源模型想通过 RNA 留下，多外显子模型要求**全部** CDS junction 都有支持（不能只有零星几个 junction）；单外显子模型要求 CDS 平均深度 ≥ `--rna-gate-min-depth`（默认 20×）。Iso-seq 精确链达标直接过门。这道门挡掉的是“零星比对造成的假结构”；
3. **同源蛋白门控**：同链蛋白命中同时满足 **一致性 ≥ 0.3、命中覆盖模型 CDS ≥ 0.5、覆盖查询蛋白 ≥ 0.5**，且模型无内部终止子。绝不把多条不同蛋白的碎片拼起来凑覆盖；
4. **可信来源**：默认 `egapx`、`eviann`（含别名 `e`）在默认可信名单里，可用 `--trusted-set NAME` 添加自己的可信来源。**注意**：可信源只保证“能留下”，排序时不会压过有直接实验证据的模型。不需要时可指定参数覆盖（如只保留你想要的源）；
5. **串联重复家族救援**：真正的串联多拷贝基因不会因为多重比对分摊了 reads 就被整窝端掉。满足几何条件（间距 ≤20 kb、CDS 长度比 ≤1.8、外显子区块数差 ≤1）且蛋白足够相似（全局相似度 ≥0.7）的相关拷贝可以共享**家族级**证据（同源蛋白、多重比对深度 ≥5 或 ≥3 倍阈值的多重 junction）；**但 unique reads、unique junction 和 Iso-seq 精确链绝不跨拷贝共享**，各算各的。串联成员**只标记、绝不合并删除**。

### 第 3 步：同座位留哪条当“主代表”？（严格证据层级）
发生冲突时（同链、CDS 双向重叠 > `--conflict-overlap` 默认 0.3；取双向比例较大者，避免嵌套短基因误删），按固定优先级选主代表：

**Iso-seq 精确链 ＞ 二代 RNA 支持链 ＞ 直接蛋白支持 ＞ 串联家族支持 ＞ 多源一致 ＞ 可信来源**

同一层级里再依次看 CDS 完整性（`complete_cds`）、结构覆盖度、Iso-seq 分子数、CDS 深度与覆盖度。**不看谁外显子多、谁 UTR 长、谁 CDS 更长。**

- **有用的落选链会“补挂”回来**：有些同座位落选结构其实是真实的可变剪接。只要满足多外显子、ORF 完整且 CDS ≥150 bp（`--reattach-min-cds`）、全部 junction 有 RNA 支持或有独立蛋白支持、通过替代链结构检查，就挂回获胜基因当备选转录本——**不新增基因、不动主代表**。每基因最多挂 2 条（`--reattach-max-per-gene`），默认每基因最多输出 3 条转录本（`--max-isoforms`，可设 1 关闭全部替代链）。
- **反义基因不互相残杀**：冲突只判同链重叠，反义链基因不会因为重叠被删掉。

每个结果里有两个好读的标签：
- `reason`（为什么留下它）：如 `2set_chain_consensus`、`unique_with_protein`、`tandem_family_support`；
- `selection`（为什么选它当代表）：如 `rna_structure_depth`、`protein_coverage`、`isoseq_chain_abundance`。

---

## 输出目录文件速查（按用途分好了，不用全看）

### 平时最常用的 6 个
| 文件 | 用途 |
|---|---|
| `final.gff3` / `final.proteins.faa` | **主结果**（全部保留基因及其对应蛋白序列，开箱即用） |
| `high_confidence.gff3` / `high_confidence.proteins.faa` | 高置信子集（只想用最稳的那批时拿它） |
| `weak.gff3` / `weak.proteins.faa` | 弱支持子集（单独复查或补充分析） |
| `qc_report.html` | 离线质量报告，浏览器直接打开：看证据分布、输入集命运、风险 Top 50、异常 BAM 提醒 |
| `decision_report.tsv` | 逐转录本裁决明细表：结构状态、证据等级、ORF 状态、保留原因 `reason`、代表依据 `selection`、复核标签 `review` 等 |

### 去 IGV 看图或接人工审校用
- `review.gff3`：建议重点人工看一眼的模型；
- `supporting_junctions.bed`：最终代表模型获支持的 junction（直接对照 BAM 看）；
- `curation_sites.bed`：按风险排好序的人工矫正任务清单（GSAman / IGV 通用）；
- `gene_confidence.bed`：全部最终基因的置信度底色轨道（BED9 itemRgb）。

### 想追溯“这颗基因为什么长这样”
- `decision_events.tsv`：每个输入模型最终成了主代表、备选转录本还是被汰（含原因与关联模型）；
- `evidence_sources.tsv`：一行一个“转录本 × 证据来源”，直接查哪套 GFF、哪个 BAM、哪条蛋白支持了它；
- `evidence_profile.tsv`：每个模型的位点编号、分层、冲突胜负、biotype、逐 BAM 支持内含子数、最低 CDS 深度，以及串联融合/旁系嵌合候选标记（**只标记提醒复查，不自动删除**）；
- `junction_evidence.tsv`：逐 junction 的 unique/multi reads、Iso-seq 分子数和 motif；
- `input_fates.tsv`、`family_rescues.tsv`、`changes.tsv`（UTR 修订记录）、`feature_counts.tsv`；
- `summary.json`：汇总统计（`genes` = `final.gff3` 总基因数，`final_genes` = 高置信子集数，`weak_genes` = 弱支持子集数，与 `decision_report.tsv` 的 `output_tier` 列对应）；
- `run_manifest.json`：完整运行审计单——命令行、全部参数、软件版本、分阶段耗时、峰值内存，以及每个输入输出文件的大小和 SHA256。**审稿或复查别人能不能复现，看这个文件最省事。**

### 常用可调参数（默认值都已按基准调好，一般不用动）
| 参数 | 默认 | 干什么用 |
|---|---|---|
| `--threads` | 4 | 线程数（建议按机器核数给 8–16） |
| `--trusted-set NAME` | — | 把指定输入集加入可信保留名单（默认可信为 `egapx`、`eviann`、`e`） |
| `--max-isoforms` | 3 | 每基因最多输出几条转录本（1–3；设 1 只出主代表） |
| `--min-sj` | 3 | 二代 junction 记为支持所需的 unique reads 数 |
| `--min-isoform-molecules` | 2 | Iso-seq 支持所需分子数 |
| `--min-protein-identity` | 0.3 | 蛋白门控最低序列一致性 |
| `--min-protein-coverage` | 0.5 | 蛋白门控最低 CDS 覆盖比例 |
| `--min-protein-query-coverage` | 0.5 | 蛋白门控最低查询蛋白覆盖比例 |
| `--rna-gate-min-depth` | 20 | 单源单外显子凭 RNA 保留的最低 CDS 深度 |
| `--conflict-overlap` | 0.3 | 同链判冲突的最大双向 CDS 重叠阈值 |
| `--id-prefix` | `REFA` | 输出基因 ID 前缀（默认生成 `REFA000001` 形式） |
| `--gff-qualifiers` | 关 | 在 GFF gene 行追加 `biotype`、`pseudo`、`partial`、非经典剪接数等属性（默认关闭以保持通用提交兼容性） |
| `--utr-consensus` | 关 | 有 Iso-seq 时用局部主导长读链修 UTR（不动 CDS） |
| `--citation` | — | 打印引用格式后退出 |

完整参数随时看 `refanno --help`。基准测试专用的消融开关（`--no-rna-gate`、`--no-family-rescue`、`--no-conflict-reattach`、`--keep-locus-conflicts`、`--uniform-source-weights`、`--no-splice-scores`、`--rank-by-source-weight`）默认全部关闭，正常用户无需开启。

---

## 可选增强：minisplice 剪接位点序列校验

`minisplice` 不依赖 RNA 数据，只用 DNA 序列给剪接供体/受体打分，conda 里暂时没有包，需要自己编译一次（很快）：

```bash
git clone https://github.com/lh3/minisplice && cd minisplice && make
```

用法：在命令里加上 `--minisplice /path/to/minisplice`。
- **没转录组时**：多外显子模型全部位点分数 ≥ `--min-splice-score`（默认 2）可记为 `sequence_supported`（只用于排序，**不能单独救活一个基因**）；
- **有转录组时也很有用**：一条 junction 明明有 reads 支持、序列分却很低，可能是多重比对造成的假象，RefAnno 会给它打 `weak_splice_sites` 复核标记，提醒你人工看一眼；
- **附带好处**：miniprot ≥0.16 时会自动用这些分数辅助同源比对（`--spsc`），提升远缘蛋白比对质量；
- 也可以直接给预训练模型 `--splice-model model.kan` 或现成全基因组分数 `--splice-scores scores.tsv.gz` 跳过训练。

---

## 自带小工具 1：检验你的注释有多少被转录证据支持（`refanno validate`）

不需要金标参考注释，只拿 Iso-seq 和二代 BAM 检验任意 GFF（RefAnno 结果或 EVM、Mikado、PASA 结果都行）。最经典的用法是**留出验证**：跑 RefAnno 时不给 `--isoseq`，跑完再用 Iso-seq 独立检验它保下的基因准不准。

**检验完整结果（直接用 `final.gff3`）：**
```bash
refanno validate \
  --gff RefAnno_out/final.gff3 \
  --genome genome.fa \
  --isoseq isoseq.bam --bam RNA.sorted.bam \
  --decision-report RefAnno_out/decision_report.tsv \
  --outdir validate_all
```

**想分开统计高置信和弱支持两层：**
```bash
refanno validate \
  --gff RefAnno_out/high_confidence.gff3 \
  --weak-gff RefAnno_out/weak.gff3 \
  --genome genome.fa \
  --isoseq isoseq.bam --bam RNA.sorted.bam \
  --decision-report RefAnno_out/decision_report.tsv \
  --outdir validate_by_tier
```

> **新手最容易踩的坑（千万别这么写）**：**不要同时传 `--gff final.gff3 --weak-gff weak.gff3`**！因为 1.5.0 起 `final.gff3` 已经包含弱支持基因了，这样传会让弱支持基因被重复算两次。分开统计就用上面的 `high_confidence.gff3` + `weak.gff3`（两份互不重叠）。

每条转录本得到一个判定：`exact`（Iso-seq 精确支持完整链）、`partial`（至少一个 junction 有支持）、`depth_only`（只有深度）、`none`（有读段但结构无支持）、`untestable`（位点无 Iso-seq 覆盖，不计入分母）。输出 `validation.tsv` 和按层×证据等级汇总的 `validation_by_class.tsv`。

## 自带小工具 2：有参考注释时算各证据层的准确率（`refanno calibrate`）

有可信参考注释（比如近缘品系高质量注释）时，算每个证据层、每个置信色带的精确率（带 Wilson 95% 置信区间）：

```bash
# 分开统计高置信层和弱支持层（两份文件互不重叠）
refanno calibrate \
  --gff RefAnno_out/high_confidence.gff3 \
  --weak-gff RefAnno_out/weak.gff3 \
  --reference trusted_annotation.gff3 \
  --outdir calibration
```
只想对完整输出算总体表现，直接 `--gff RefAnno_out/final.gff3` 即可（同样别和 `weak.gff3` 重复传）。结果在 `calibration_by_class.tsv` 和 `calibration_by_band.tsv`。

---

## 上游数据准备小贴士（少走弯路）

### 二代 RNA-seq BAM（STAR）
- **只给 RNA-seq BAM**！不要把 ATAC、Hi-C、DNA 重测序 BAM 传进 `--bam`——它们没有剪接信号，会被当成 CDS 深度误导单外显子判断。如果某个 BAM 含剪接 reads 比例低于 1%，RefAnno 会主动在日志里警告（统计写入 `run_manifest.json`）。
- 推荐 STAR 双遍比对（`--twopassMode Basic`）方便发现未注释的新 junction；保留 `NH` 标签区分 unique/multi 比对、`XS` 标签辅助判断链方向：
```bash
STAR --genomeDir star_index --readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz \
  --readFilesCommand zcat --runThreadN 16 --twopassMode Basic \
  --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
  --outFilterMultimapNmax 200 --outFilterMultimapScoreRange 50 --outFilterMismatchNmax 50 \
  --outSAMattributes NH HI AS nM NM MD jM jI XS MC --outSAMprimaryFlag AllBestScore \
  --outSAMtype BAM SortedByCoordinate --genomeLoad NoSharedMemory
samtools index -c Aligned.sortedByCoord.out.bam
```
（RefAnno 顺序扫一遍 BAM 同时算深度和 junction，不强制要求已排序或建索引，但排好序建索引方便你在 IGV 里一起看。）

### 可选 Iso-seq（minimap2）
```bash
minimap2 -ax splice:hq -ub --secondary=no -t 16 genome.fa isoseq.hifi.fastq.gz \
  | samtools sort -@ 8 -o isoseq.bam -
samtools index -c isoseq.bam
```
注意用 `-ub` 而不是 `-uf`，避免负链转录本链向判错。质量稍差的三代读段用 `-x splice` 代替 `-x splice:hq`。

### 蛋白证据 `--proteins` 的最重要提醒
**请给“近缘的其他物种”的蛋白**（比如给拟南芥注释就用药用野生近缘种或拟南芥属近缘种蛋白），**不要拿待注释基因组自己预测出来的蛋白**！用自己蛋白会变成“预测器自己证明自己对了”，分辨不出假基因和转座子 ORF。RefAnno 发现超过 30% 的蛋白命中一致性为 1.0 时会在运行时警告你。

---

## 常见问题（FAQ）

**Q1：`final.gff3`、`high_confidence.gff3` 和 `weak.gff3` 到底什么关系？**
A：`final.gff3` = 全部保留基因（完整主结果），`high_confidence.gff3`（高置信）和 `weak.gff3`（弱支持）是它的两个互不重叠的子集，两者合起来正好等于 `final.gff3`。平时直接用 `final.gff3` 即可，追求极致稳妥再单独用 `high_confidence.gff3`。

**Q2：我是 1.4.x 老用户，原来脚本里写的 `final.gff3` 怎么办？**
A：如果你原脚本想要的是“纯高置信”，把路径改成 `high_confidence.gff3` 就行；如果你本来就要合并集，现在直接用 `final.gff3` 还省了一步合并。

**Q3：无转录组的物种结果里 `untested` 多正常吗？**
A：正常，没有 RNA 数据时模型状态就是 `untested`。此时主要看蛋白支持、多源链共识，以及可选的 minisplice 序列分；建议对弱支持或标了 `review` 的基因用 GSAman 配合近缘蛋白和序列做一轮人工抽查。

**Q4：为什么多源一致 2 个源但边界略偏的两个模型没被拼成一条新链？**
A：这是刻意设计。RefAnno 按**完整 CDS 内含子链**分组，绝不把不同模型的片段拼起来合成新基因；一条部分错的链不会继承另一条链的局部票数。

**Q5：结果能直接拿去投 GenBank 或发文章用吗？**
A：可以，输出是标准 GFF3（含 CDS/exon/mRNA 和属性）。如果有物种特定提交规范（如 NCBI 的 `gene`/`locus_tag` 要求），按提交要求补一下对应属性即可；开 `--gff-qualifiers` 可附加 `pseudo`、`partial` 等提示字段。

---

## 开发者与测试

代码按职责拆分在 `refanno/` 目录下（`cli.py` 主入口，`adjudication.py` 保留与代表裁决，`consensus.py` 异构体与 UTR 共识，`output.py` 文件与报告输出，`validate.py` / `calibrate.py` 两个子命令，`audit.py` 审计清单）。

开发模式安装与跑测试：
```bash
python -m pip install --no-deps -e .
python -m unittest discover -v
```
测试覆盖端到端合成 BAM/蛋白/串联救援、冲突补挂、RNA 门控消融、多文件一致性以及 golden 基线指纹比对；若有意修改输出格式，运行 `python -m tests.update_golden` 更新基线并请在提交说明里写清楚原因。GitHub Actions 会对每次 push 和 PR 自动跑测试，打 `v*` 标签自动构建推送容器镜像到 GHCR。

基准对比脚本在 `bench/`（输入下载、STAR/minimap2 比对、指标统计、分层与消融），详细说明见 `bench/README.md`。

## 许可证与引用

RefAnno 采用 **MIT License**（详见 `LICENSE`）。
- 运行 `refanno --citation` 查看引用说明；仓库根目录的 `CITATION.cff` 支持 Zenodo 自动生成版本 DOI。
在文章中使用本软件时，请注明所用软件版本号。RefAnno 论文正在整理中，发表后请一并引用。
## 版本迭代

### v1.5.1（2027-01）
- **修复跨位点异构体挂接导致的多位点合并异常**：此前接入 Iso-seq 等证据时，异构体挂接与冲突补挂可能把与邻近保留位点存在跨位点冲突的候选模型挂到当前基因名下，使其 CDS 被算入该基因的并集，在基因级统计或下游分析中产生多余的位点合并。现在默认在挂接或补挂前对备选异构体做与其他主代表一致的 CDS 冲突检查（沿用 `--conflict-overlap` 阈值），跨位点冲突候选不再挂入；如需旧行为可加 `--allow-cross-locus-isoforms`。
- **大幅加速 Iso-seq 证据检索**：重构 `IsoIndex` 索引（预计算链内含子缓存、按精确内含子链直达检索、按稀有剪接位点倒排检索）并优化重叠碱基计算，带 Iso-seq 运行时的模型评估、UTR 共识和结果写出阶段显著提速，输出结果保持一致。
- 新增跨位点异构体护栏单元测试；完整测试套件全部通过。

### v1.5.0（2027-01）
- 默认主结果 `final.gff3` 统一存放全部保留基因（高置信层 + 弱支持层），新增 `high_confidence.gff3` 单独提供高置信子集，gene 行新增 `annotation_tier` 属性。
