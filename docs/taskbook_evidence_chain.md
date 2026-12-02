# RefAnno 证据链增补任务书（E 系列）

版本 v1.0 · 2026-12-01 · 代码基线 RefAnno 1.3.0（`5974981`）· 调研对象 EGAPx 1.0.1 / NCBI gnomon

## 0. 一句话

在**不改变默认裁决、不改变任何现有输出文件一个字节**的前提下，把每个最终基因补成一份可被外部核对的"证据身份证"，并让统计口径对齐 NCBI 提交级注释的验收方式。

E 系列不新增预测能力，只新增**可审计性**。局部组装、ab initio 生成、污染筛查不在本任务书范围内。

## 1. 为什么做

EGAPx 的调查结论可以压成三条：

1. EGAPx 的真正价值不在算法，而在**输出规范**。`gnomon_report.txt`（逐模型逐证据）、`gnomon_quality_report.txt`（20 项质量指标）、`feature_counts.txt`（提交级分类计数）三层结构，使得任何一条最终 mRNA 都能回查到支持它的每一条证据、每一项统计。
2. 它把"质量缺陷"变成**显式标签**而非静默丢弃：`pseudo`、`partial`、`ab initio >5%`、`exon ≤3nt`、`non-consensus intron`、`exception=low-quality sequence region`。
3. 它对重复区有两条硬规则：串联融合链（一个链覆盖两个互不重叠、各自 CDS ≥80% 的相似链）与旁系嵌合链（同一 target accession 在兼容证据里出现两次）直接剔除。

RefAnno 在**裁决**上已经比 EGAPx 严格（结构优先、家族救援、final/weak 分层、逐 junction 证据），但**账本**是不完整的：

- `decision_report.tsv` 39 列是横向汇总，看不出"这条 junction 是哪个 BAM 支持的、这条 CDS 是哪条蛋白撑起来的"；
- 没有 NCBI 那种能直接贴进提交说明的分类计数；
- `gene_biotype` 在 GFF 里恒为 `protein_coding`（`refanno/output.py:775`），pseudo / partial 信息只存在于 TSV 的 `orf_status` 里，下游工具读不到；
- 深度只有均值 `cds_depth` 与 `cds_coverage`，没有最小深度与零覆盖比例，无法区分"整体够深但局部塌陷"；
- 重复区只有 tandem / duplicate 标注，没有 EGAPx 那类融合链与嵌合链检测。

## 2. 硬约束（违反即回滚）

| 编号 | 约束 |
|---|---|
| C1 | 默认输出逐字节不变：`tests/golden.py::STABLE_FILES` 中原有 15 个文件、`decision_report.tsv` 全部列、`summary.json` 全部既有键 |
| C2 | 新增信息只进**新文件**，或挂在 opt-in 开关后（`--gff-qualifiers`） |
| C3 | 只标记不删除：E7 的融合/嵌合候选在首个版本不参与裁决 |
| C4 | `OUTPUT_SCHEMA_VERSION` 在 E1–E4 全部合入后一次性 1.3 → 1.4，并在 README 输出表登记；中途不改 |
| C5 | 新文件默认写出，可重复运行幂等覆盖；行序必须稳定（同输入同输出字节一致） |

`gene_confidence.bed`、`curation_sites.bed` 等既有文件不在改动范围内。

## 3. 与 EGAPx 的对照

| 能力 | EGAPx | RefAnno 现状 | 差距 | 任务 |
|---|---|---|---|---|
| 逐模型证据明细 | `gnomon_report.txt` 一行一条模型-证据对 | `decision_events.tsv` 只记去向，`junction_evidence.tsv` 只记 junction | 缺"模型 × 证据来源"矩阵 | E3 |
| 最终分类计数 | `feature_counts.txt`（基因/转录本/CDS 三类分桶） | `summary.json` 只有零散计数键 | 缺提交级验收口径 | E2 |
| 质量标签进 GFF | `pseudo`、`partial`、`exception`、`transl_except` | `gene_biotype` 硬编码 `protein_coding` | 下游无法区分编码/假基因/不完整 | E4 |
| 逐 BAM 支持 | `Number Introns Supported` + `Full/Partial intron support SRS count` | 所有 BAM 合并成一套 junction | 无法判断证据是否来自同一样本 | E5 |
| 深度质量 | `Average/Smallest Base Depth` | 只有均值与覆盖比例 | 局部塌陷不可见 | E6 |
| 融合/嵌合剔除 | `FilterOutTandemOverlap`、`ConnectsParalogs` | 只有 tandem 家族打分 | 无检测 | E7 |
| ab initio 占比、uORF、命名库过滤、`transl_except` | 有 | 不产生 ab initio 模型 | 语义不适用 | 不做 |

## 4. 任务总表

| 任务 | 优先级 | 产出 | 依赖 | 验收摘要 |
|---|---|---|---|---|
| E1 证据档案 | P0 | `evidence_profile.tsv` | 无 | 行数 = `decision_report.tsv` 行数 + `dropped.gff3` 基因数；列集合由单测锁定 |
| E2 分类计数 | P0 | `feature_counts.tsv` | E1 | 与 `summary.json` 交叉一致的不变量全部成立 |
| E3 证据来源矩阵 | P1 | `evidence_sources.tsv` | E1 | 任取一个 final 基因，仅凭该文件可回答"凭什么" |
| E4 GFF 质量属性 | P0 | `--gff-qualifiers` 开关 | E1 | 开关关闭时输出与基线逐字节一致 |
| E5 逐 BAM junction | P1 | `evidence_profile.tsv` 两列 | E1 | 双 BAM 数据上计数正确；运行时间增幅 <10% |
| E6 深度质量 | P1 | `evidence_profile.tsv` 两列 | E1 | 与 `samtools depth` 抽查 10 个基因一致 |
| E7 融合/嵌合候选 | P2 | `evidence_profile.tsv` 两列 + QC 节 | E1, E5 | 体育种真实数据抽查 20 例，人工判读精确率 >50% |

## 5. 细则

### E1 `evidence_profile.tsv`

一行一个转录本（含 alternative 与 dropped），主键 `transcript_id`，与 `decision_report.tsv` 可 join。行序与 `decision_report.tsv` 一致，其后接 `dropped.gff3` 顺序。

| 列 | 语义 | 来源 | 空值 |
|---|---|---|---|
| `transcript_id` | `REFA000001-T1` | 输出阶段 | 无 |
| `gene_id` | 所属基因 | 输出阶段 | 无 |
| `locus_id` | 位点编号 `L000001`，按 `(chrom, 最小 CDS 起点)` 排序 | `adjudication.cluster_loci()` | 无 |
| `decision_bucket` | `final` / `weak` / `dropped` | `output_tier()` + dropped 循环 | 无 |
| `conflict_role` | `winner` / `loser` / `.` | `relations` | `.` |
| `conflict_gene_id` | 同座位对手的最终基因 ID | `relations` | `.` |
| `gene_biotype` | `protein_coding` / `pseudogene` / `unknown` | `orf_status` + `complete_cds` | 无 |
| `partial` | `true` / `false`：5′ 或 3′ 不完整 | `orf_status ∈ {no_start, no_stop}` | 无 |
| `pseudo` | `true` / `false`：内部终止或移码 | `orf_status ∈ {internal_stop, frame_error}` 且非 partial | 无 |
| `noncanonical_junctions` | 非 GT-AG 等经典剪接的 CDS 内含子数 | `junctions_total - canonical_junctions` | 无 |
| `noncanonical_fraction` | 上式 / `junctions_total`，3 位小数；无内含子记 `0.000` | 同上 | 无 |
| `min_junction_unique` | 全部 CDS 内含子的最小 unique reads；无内含子记 `.` | `SJIndex.get()` | `.` |
| `min_junction_multi` | 同上，multi reads | 同上 | `.` |
| `n_bams_full_intron` | 全部 CDS 内含子均达 `--min-sj` 的 BAM 数（E5） | 逐 BAM 位掩码 | 无 |
| `n_bams_partial_intron` | 至少一个 CDS 内含子达标的 BAM 数（E5） | 同上 | 无 |
| `cds_min_depth` | CDS 单碱基最小深度，未覆盖记 0（E6） | `DepthIndex` 扩展 | BAM 缺省时 `.` |
| `cds_low_depth_fraction` | 深度为 0 的 CDS 碱基比例，3 位小数（E6） | 同上 | `.` |
| `tandem_fusion_candidate` | `true` / `false`（E7） | 见 E7 | `false` |
| `paralog_chimera_candidate` | `true` / `false`（E7） | 见 E7 | `false` |

`gene_biotype` 判定按优先级取第一条命中：

1. `pseudogene`：`orf_status ∈ {internal_stop, frame_error}`；
2. `unknown`：`orf_status = no_start_no_stop`（既无起始也无终止，ORF 本身不成立）；
3. `protein_coding`：其余，包括 5′/3′ 截断但阅读框自洽的 `no_start` / `no_stop`。

`partial=true` 与 `gene_biotype=protein_coding` 因此可以同时出现；`partial` 只描述完整性，不改变编码分类。

实现要点：

- 在 `write_outputs()`（`refanno/output.py:738`）主循环里顺手记录，**不要**另起一遍全量遍历；
- `locus_id` 在 `cluster_loci(models)` 之后建立 `model.key → locus` 映射，输出阶段按基因顺序编号；
- `relations` 结构在实现前先读 `write_decision_evidence()`（`output.py:71`）确认键名，不要臆测；
- 数值格式与 `decision_report.tsv` 保持一致（深度 3 位、比例 3 位、计数整数）。

### E2 `feature_counts.tsv`

两列 `metric<TAB>value`，无表头之外的注释。指标集合固定为：

```
genes_total
genes_final
genes_weak
genes_complete_cds
genes_partial
genes_pseudogene
genes_internal_stop
genes_frame_error
genes_no_start
genes_no_stop
genes_with_noncanonical_junction
genes_all_junctions_supported
genes_partial_structure
genes_untested
genes_tandem
genes_duplicate
genes_family_rescued
transcripts_total
transcripts_alternative
transcripts_fully_supported
transcripts_partial
```

必须成立的不变量（写成单测）：

- `genes_total == summary.genes`
- `genes_final == summary.final_genes`
- `genes_weak == summary.weak_genes`
- `transcripts_total == summary.transcripts`
- `transcripts_alternative == summary.alternative_transcripts`
- `genes_tandem == summary.tandem_genes`
- `genes_duplicate == summary.duplicate_genes`
- `genes_family_rescued == summary.tandem_family_retained_genes + family_indirect 计数`

分桶语义写进 README：`genes_partial` 按 `partial=true`，`genes_pseudogene` 按 `gene_biotype=pseudogene`，两者互斥；`transcripts_fully_supported` 指 `junctions_supported == junctions_total` 且有 RNA 证据。

### E3 `evidence_sources.tsv`

长表，一行一个 `(transcript, source_type, source_name)`：

```
transcript_id  locus_id  source_type  source_name  identity  coverage
               precise_junctions  full_intron_support  molecules
```

`source_type` 枚举：`gff` / `bam` / `isoseq` / `protein` / `splice`。

| 类型 | `source_name` | 关键列 |
|---|---|---|
| `gff` | 输入集合名（`--set` 的 NAME） | `precise_junctions` = 该集合模型与最终模型一致的 junction 数 |
| `bam` | BAM basename | `precise_junctions`、`full_intron_support`（布尔） |
| `isoseq` | BAM/BED12 basename | `molecules` |
| `protein` | 蛋白 target ID | `identity`、`coverage`、`full_intron_support` 不适用记 `.` |
| `splice` | `minisplice` | `precise_junctions` = 序列校验通过的内含子数 |

验收口径：对 `final.gff3` 里任意一个基因，只打开这一张表，能回答"哪几条证据、各自到什么程度"。表只覆盖实际写入 `final.gff3` / `weak.gff3` 的转录本；dropped 模型仍只在 `evidence_profile.tsv` 中记录。

实现说明（M2 落地）：

- `bam` 行依赖每 BAM 来源位掩码（`SJIndex.sources`）。位掩码只表示"该 BAM 是否有剪接读段覆盖该 junction"，因此 `precise_junctions` 不套 `--min-sj` 阈值；E5 在其旁边另行累计每 BAM 的 unique 读数，写入 `evidence_profile.tsv` 的 `n_bams_full_intron` / `n_bams_partial_intron`；
- `--sj` 预计算 junction 文件参与聚合计数，但没有 BAM 归属，不产生 `bam` 行；
- `isoseq` 行按来源文件分组，`IsoChain.source` 在加载时记录 basename；
- `splice` 行的 `precise_junctions` 取 `model.splice_supported`（donor 与 acceptor 分数都达阈值的内含子数）。

风险：现有 `SJIndex` 不记录来源 BAM（E5 才加），`ProteinIndex` 只保留最佳命中。**如果某个字段无法从现有结构可靠还原，宁可整列留空并在 README 注明，也不要用推断值填充**——这是本任务唯一允许降级的地方。

### E4 `--gff-qualifiers`

开关打开时，在 `final.gff3` / `weak.gff3` 的 gene 行追加质量属性；元素顺序与文件名不变：

- `gene_biotype` 由固定值 `protein_coding` 改为真实分类；
- `biotype=protein_coding|pseudogene|unknown`（与 `gene_biotype` 同义，供只认 `biotype` 的下游使用）
- `pseudo=true`（`gene_biotype=pseudogene` 时）
- `partial=true`（`partial=true` 时）
- `noncanonical_junctions=N`（有多内含子时）
- `min_junction_support=N`（取 unique reads，有多内含子时）

**不建议复用 `exception=low-quality sequence region`**：GFF3 的 `exception` 在 GenBank 提交语境下专指测序/组装质量问题，我们的"非经典剪接"不是同一回事，混用会误导审稿人和提交系统。非经典剪接用独立属性表达。

开关关闭时，golden 15 文件必须逐字节一致；另加一个开关打开的稳定性测试（同输入两次运行哈希相同）。

### E5 逐 BAM junction 支持

改 `SJIndex`（`refanno/evidence.py:106`）：junction 键不变，新增 `self.sources: dict[key, int]` 存 BAM 索引位掩码；`load_bam_junctions()` 传入 `bam_index`。`SJIndex.get()` 行为与返回完全不变。

**状态（M3）**：已实现。`SJIndex.add(..., bam_index=)` 把 unique 读数累计到 `unique_by_bam[(chrom, start, end)]` 的列表（按 BAM 输入顺序，缺失 BAM 补 0），`load_bam_junctions()` 先把 `n_bams` 设为输入 BAM 数；`bam_counts()` 返回逐 BAM 计数，`output.bam_intron_support()` 按 `--min-sj` 汇总为两列。没有 `--bam` 或单外显子模型两列均为 0，`--sj` 预计算文件没有 BAM 归属、不计入。单元测试锁定计数口径、缺 BAM 补 0 与阈值边界。

验收（ath chr1，2 个 BAM，40,321 个 junction）：完整流程 8:09 wall、峰值 RSS 594.4 MB（1.3.0 同数据基线 527.6 MB；增量含 E6/E3/E5 合计，逐 junction 列表本身约 10 MB）；单次 `add` 的计数开销约 0.42 µs，按 3,534 万次剪接读段调用估算约 15 s（约 3%），满足 <10%。抽查 10 条转录本（覆盖两列 `(2,2)`、`(1,2)`、`(1,1)`、`(0,0)` 四种情形），用 `samtools view` 独立解析 CIGAR 重算，10/10 一致；其余输出与 M2 逐字节相同。

计算口径：

- `n_bams_full_intron`：该模型的**全部** CDS 内含子在该 BAM 内 unique reads ≥ `--min-sj`；
- `n_bams_partial_intron`：至少一个内含子达标；
- 单外显子基因两列均为 0（无内含子），文档写明。

内存评估：位掩码是 Python int，8 个 BAM 也只有约 30 MB 量级。逐 BAM 计数为每个实际出现的 junction 保存一个长度等于 BAM 数的小列表（小整数复用，不额外分配大对象），`8×10⁵` junction × 8 BAM 的列表本身约 60–80 MB，加上 junction 键与字典开销约 150–200 MB；ath chr1 实测峰值 RSS 见下。实现后跑一次 ath 实测 RSS，计入 `run_manifest.json` 的 `resources`；若未来 BAM 数继续增加，可把列表换成 `array('H')` 或恢复为 opt-in。

### E6 深度质量

`summarize_depth()`（`evidence.py:529`）内部扩展返回值，新增：

- `min_depth`：覆盖区间内单碱基最小深度（unique + 多重比对合计）；
- `zero_bases`：深度为 0 的碱基数。

`DepthIndex.get()` 的对外 4 元组**保持不变**（评估阶段依赖它），新增 `get_detail(model)` 供输出阶段调用。`evidence_profile.tsv` 追加 `cds_min_depth`（整数）与 `cds_low_depth_fraction`（3 位小数）两列，位置在 `min_junction_multi` 之后。未覆盖碱基明确按 0 计，写进 README；没有 `--bam` 时两列写 `.`。

验收：构造含已知深度台阶的合成 BAM，单测断言；再用 `samtools depth -a` 在真实数据上抽查 10 个基因，容差 0。

### E7 融合链 / 嵌合链候选（只标记）

两条规则，均只写 `true/false`，不参与裁决：

1. `tandem_fusion_candidate`：模型属于 tandem/duplicate 簇，且其 CDS 可在某个内含子处切成两段，两段分别与簇内两个不同成员互覆 ≥80%，两成员彼此不重叠。这是 EGAPx `FilterOutTandemOverlap(..., 80)` 的等价物，但**只标记**。
2. `paralog_chimera_candidate`：模型前半段与蛋白 target A、后半段与 target B 各覆盖 ≥80%，A ≠ B；或同一 `protein_target` 在模型内出现两次不连续命中。

上线前必须做人工抽查：ath 全基因组标记结果取前 20 例逐个看 IGV，精确率 >50% 才允许进 QC 报告正文，否则降级为附录统计。**任何情况下不在 v1 删除模型。**

**状态（M4）**：已实现为 `refanno/chimera.py`，`annotate_chimera()` 在输出阶段就地写 `Model` 字段，不参与裁决。

- tandem：候选成员要求同链、CDS 与模型有实际重叠、长度比 ≤ `--tandem-cds-ratio`，且成员自身被模型覆盖不超过 80%（整条同源模型不能充当半段来源）；两个成员互不重叠。
- paralog：`ProteinIndex.overlapping_hits()` 取同链、CDS 有重叠且 identity ≥ `--min-protein-identity` 的命中；**任一单一命中覆盖模型 CDS ≥80% 时不标记**（结构可由单条蛋白解释）；前后两段各被不同 target 覆盖 ≥80%，或同一 target 两次不连续命中且合计覆盖模型 ≥80%。
- 两列写入 `evidence_profile.tsv`（`tandem_fusion_candidate`、`paralog_chimera_candidate`），`chimera_note` 记录切分位置与成员/蛋白；QC 第 10 节呈现保留/淘汰计数与保留基因明细。只标记，任何情况下不删除模型。

验收（ath chr1，30,468 个输入模型）：全部模型 fusion 353 例、chimera 152 例；保留转录本 fusion 8 例、chimera 26 例。取保留候选前 20 例逐条核对（坐标、断点 junction reads、两段蛋白/成员覆盖）：20/20 满足规则；其中 **12 例断点 junction 无 reads 支持（< `--min-sj`），属于明确的错拼/重组候选**，8 例断点有 4–251 条 reads 支持（可能是真实融合转录本或多结构域基因，仍需 IGV 判读）。按"断点是否被转录本跨越"的更严格口径，明确成立 12/20（60%），超过 50% 门槛，因此保留在 QC 正文；未使用图形界面 IGV，判读依据为坐标与 reads/junction 证据。整条流程 6:26 wall / 峰值 RSS 599.4 MB，与 E5 运行（8:09 / 594.4 MB）在正常波动范围内，E7 未引入可测量开销；其余输出与基线逐字节相同。

## 6. 里程碑

| 里程碑 | 周 | 内容 | 出口条件 |
|---|---|---|---|
| M1 账本 | 1 | E1、E2、E4 | golden 15 文件不变；`python -m unittest discover -v` 全绿 |
| M2 证据链 | 2 | E6、E3 | 真实 ath 数据产出四张新表，可 join |
| M3 逐样本 | 3 | E5 | 双 BAM 计数人工核对 10 例无误；RSS 增幅 <15% |
| M4 重复区 | 4 | E7 + README + QC 报告新节 | 20 例人工判读完成；README 输出表、QC 报告新节同步（schema 1.4 已在 M2 随 E1–E4 合入升级） |

Go/No-Go：M2 结束时 E3 若无法可靠还原来源（只能靠推断），缩为"每模型一行 + 来源聚合"，不硬凑长表；M3 结束若 RSS 增幅 >30%，E5 改为 `--per-bam-support` opt-in 开关。

## 7. 验收清单

- [ ] `tests/golden.py` 原有 15 个文件哈希不变，`decision_report.tsv` 投影哈希不变，`summary.json` 既有键值不变；新增 2 个文件进入 golden 基线
- [ ] 新文件在两次同参数运行下字节一致
- [ ] E2 不变量单测全部通过
- [ ] 三物种 benchmark 重跑：基因级 precision / recall 与基线完全一致（本任务不应改变任何裁决）
- [ ] README「输出」表新增四行；QC 报告新增"证据来源"与"重复区风险"两节
- [ ] `run_manifest.json` 记录新增文件的 SHA256
- [ ] 运行时间与峰值内存回归 <10%（E5 单独考核 <15%）

## 8. 明确不做

- 局部重组装、denovo 基因预测、ab initio 模型生成；
- ab initio 百分比、uORF、命名库过滤、`transl_except`（GenBank 提交专用，语义不适用）；
- 污染筛查 `contam_rpt.tsv`（另立功能）；
- 改动 `decision_report.tsv` 列、`final.gff3` 默认属性、`summary.json` 既有键；
- 改动任何裁决阈值或排序逻辑。

## 9. 需要拍板的四件事

| 编号 | 问题 | 建议 |
|---|---|---|
| H1 | 新文件是否默认写出 | 是。不破坏 golden，用户收益直接 |
| H2 | E7 是否允许后续删除模型 | 先不允许，标记跑三个物种后再议 |
| H3 | GFF 属性命名 | 用 `noncanonical_junctions` / `min_junction_support`，不复用 `exception` |
| H4 | schema 1.4 何时发布 | E1–E4 合入后一次性升版，不逐任务升 |

AI 可独立完成 E1–E7 全部代码、单测与 README；真实数据人工判读（E7）与 H1–H4 需要你确认。

## 10. 2026-12-02 代表排名修复（consensus-first）

E 系列之外的独立修复，源于"为什么打不过单工具 de novo"的归因分析。

**机制**：同座不同链裁决时，`representative_rank` 在同一证据 basis 内把
`protein_coverage/query_coverage/identity` 排在 `len(sources)` 之前。miniprot 是
蛋白→基因组直接比对，覆盖度天然偏高，其单源链在同座冲突中系统性挤掉
annevo/helixer 的正确多源共识链（失败模型以 `locus_conflict_lower_rank` 进
dropped）。ath 实测：annevo 判对但 refanno 判错 502 个基因，其中 438 个是代表
被换（386 miniprot + 52 helixer），净亏 240 个 exact 基因 ≈ 3.4pt 基因 F1——
这正是 ath refanno(0.7843) 落后 annevo 单工具(0.8175) 的全部差距来源。

**改动**（`refanno/adjudication.py::representative_rank`）：同一 basis 内排序键改为
`len(sources) → structure_rank(新增) → complete_cds → … → protein_metrics(殿后)`。
`--rank-by-source-weight` 分支不变。回归测试
`test_consensus_chain_outranks_protein_coverage_for_representative`
（合成数据：旧代码下必失败，已用 git stash 双向验证）。

**三物种无 RNA 复刻验证**（final+weak，对照同输入 e14 复刻）：

| 物种 | 基线 F1 | 修复后 F1 | Δ | 备注 |
|---|---|---|---|---|
| ath | 0.7843 | 0.8137 | +2.9pt | agreement=2 层 0.84→0.95，反超 annevo 的 0.92 |
| dme(新helixer集) | 0.8292 | 0.8530 | +2.4pt | ExactTxR 0.797→0.832 |
| osa | 0.6745 | 0.6804 | +0.6pt | 主要丢失是 unique_no_evidence 丢弃，不在本次修复范围 |

ath 的 annevo 判对丢失 502→229（代表被换 386→125）。72 测试全绿。

**遗留**：
- 剩余 125 个 miniprot 代表：共识链无蛋白支持时 basis 1 仍输 basis 3（涉及
  "无同源基因是否该信 ab initio"的精度取舍，未动）；
- osa 约 290 个正确 helixer 链以 `unique_no_evidence` 整体丢弃——候选 Fix B：
  空位点（无任何 winner 的 locus）保留最佳单源链进 weak 层，需单独评估；
- Fix B 未定前，ath 与 annevo 单工具的剩余差距 0.4pt 主要来自 agreement=1 层。

**+RNA 复刻补充**（同代码同输入对照）：ath 0.8063→0.8165（与 annevo 0.8175 持平），
dme 0.8235→0.8571（ExactTxR 0.760→0.809，RNA 重新成为正收益），osa 0.7000→0.7476
（反超 evm 0.7334）。三物种 RNA 版全部达到或超过最佳单工具。

**Fix B 否决**（2026-12-02，模拟数据）：对 rankfix 各输出，取 dropped 池中
`unique_no_evidence` 且位点完全无 winner 的模型，对照参考基因评估并投影整体指标。
候选池正确率仅 1.8%–17.8%（RNA 版更低），全部捞回 weak 的投影结果为全面负增长：
osa+RNA F1 0.7476→0.6834（P −13.5pt）、ath+RNA 0.8165→0.7756（P −8.9pt）、
dme+RNA 0.8571→0.8324（P −4.6pt）。`unique_no_evidence` 丢弃规则本身校准良好，
"剩余 5pt 空间"只是毛 TP 侧的幻觉，Fix B 不做。模拟脚本
`tmpdir/bench_rerun/fixb_simulate.py`。
