# 输入规范、统计口径和错误防护

> 当前稳定版为 [v1.0.0](RELEASE.md)。首次部署请先核验版本和运行环境，只用合成数据测试。

## 1. 适用范围与输入

适用于混合来源的常规双端 bulk RNA-seq，以基因作为分析单位。单端、UMI、单细胞、单核和长读长需要不同流程。宿主为澄黄滨珊瑚 Porites lutea，共生藻使用 C15 参考。物种标签描述比对到哪套参考，不能直接证明共生藻的生物学身份或绝对丰度。

所有表格为 UTF-8，TAB 分隔，不加引号，不含嵌入换行、TAB 和空行。样本、组名、批次、配对及对比标签以英文字母或数字开头，后续可含短横线、下划线或点。区分大小写。不允许用样本名前缀推断实验组。保持每个样本的片段名称全库唯一。

### 双物种参考

| 输入文件 | 检查 |
|---|---|
| `HOST.fa`、`SYMB.fa` | 标准 FASTA，序列头第一个空白字段前为 contig ID。禁止重复、空序列、非法字符 |
| `HOST.gtf`、`SYMB.gtf` | 与各自 FASTA 同一组装版本，九列坐标，外显子具备双引号包裹的 gene_id、transcript_id。四个文件均支持追加 `.gz`，不得压缩和未压缩版并存 |

宿主候选为 [GCF_958299795.1 及其 RefSeq 注释](https://www.ncbi.nlm.nih.gov/refseq/annotation_euk/Porites_lutea/GCF_958299795.1-RS_2025_04/)。C15 候选为 SymbC15_plutea_v2.1，需自行核实对应基因模型。不要把旧版本 GFF 直接套到名称相近的新 FASTA 上。程序能核验 contig、坐标范围、外显子链、基因跨 contig/链冲突和转录本归属，但不能仅凭坐标范围证明组装版本相同。首次使用前应核实来源版本、散列和已知基因位置。

已有规范 GTF 时直接使用。若拿到 GFF3，先在新文件中转换。

```bash
python3 prepare.py gff3 /data/dual/annotations/host.gff3.gz /data/dual/source/HOST.gtf
python3 prepare.py gff3 /data/dual/annotations/symb.gff3.gz /data/dual/source/SYMB.gtf
```

转换器仅支持 gene 或 pseudogene 经多层 Parent 关系至 exon，也能将直接挂在基因上的外显子逐条隔离，解析 ID 和 Parent，允许单个外显子归属于多个不同转录本。输出保留原始 gene feature 的 ID，含原前缀。默认阻断无 exon 的基因、没有明确父关系或多义归属。GTF 显式空 transcript_id 将逐外显子赋隔离 ID，见 reference 下的 *_unlinked.txt。不会把 CDS 自动当作全长外显子。转换后请比较转换日志与 `genes.txt`、`transcripts.txt`，特别检查没有建模外显子的基因和非编码 RNA 覆盖。不要为追求高分配率而混用不同版本注释。

### 只有基因跨度的记录

先按默认方式转换，检查错误中指出的临时审计表。仅在核实记录确实没有子特征、没有可定量外显子时，才在新的输出路径显式启用以下选项。

```bash
python3 prepare.py gff3 /data/dual/annotations/symb.gff3.gz /data/dual/source/SYMB.gtf --exclude-span-only
```

成功时另存 `SYMB.gtf.no_exon.txt`，记录原始 ID、类型、坐标、链、原因和操作，无排除项时仅有表头。失败时检查 `.partial-*` 旁的同名审计表。保留原 GFF3、生成的 GTF 和审计表。GFF3 开关只允许没有任何直接子特征的 gene 或 pseudogene 被排除，不能绕过 CDS、转录本或其他子特征，也不能自动修补 exon 的缺失 Parent。全部基因均无可用外显子时仍拒绝转换。已有 GTF 时用 settings.json 的 `exclude_span_only`，它与转换开关互不联动，参见 [部署说明](DEPLOY.md)。

联合索引仅使用外显子模型，两物种 contig、gene、transcript 增加 `HOST_`、`SYMB_` 前缀。共享同一原始名称不会互相覆盖。基因长度为全部转录本同一基因的外显子坐标并集长度，闭区间，非重复区域只算一次。用独立计算结果与 featureCounts 输出的 Length 逐基因比较。

### 样本与对比

`config/samples.tsv` 和 `config/contrasts.tsv` 都仅含表头，复制后填写工作区副本。下面描述字段，仓库不预填任何实验关系。

| 文件 | 字段 | 要求 |
|---|---|---|
| samples | sample_id | 逐字匹配 FASTQ 和小包 ID，每行一个独立样本 |
| samples | group | 生物学组别 |
| samples | colony | 母群体或配对单元，独立设计且无对应关系时留空 |
| samples | batch | 真实建库或技术批次，无此因素时留空。VPS 的运行批次不作为生物学批次 |
| contrasts | contrast | 本次比较唯一名称 |
| contrasts | treatment | 处理组，也是 log₂FC 分子 |
| contrasts | control | 对照组，也是 log₂FC 分母 |
| contrasts | design | `group`、`paired`、`batch` 或 `paired_batch` |

空字段仍需保留 TAB。`group`、`paired`、`batch`、`paired_batch` 分别对应 `~group`、`~colony+group`、`~batch+group` 和 `~batch+colony+group`。配对要求两组单元一一对应，组内同一个单元只能出现一次。多批次时选择能够估计批次效应的设计。如果配对单元已完全包含批次信息，重复加入批次可能导致秩不足。R 对完整模型检查秩和剩余自由度，失败就停止，不自动改成更简单的模型。

`min_replicates` 默认 2，是每个比较组做差异检验的计算下限，不能据此保证统计功效。它不限制单样本比对、定量、注释和阶段汇总。没有配对信息时不会自动假设两组独立或配对；以明确填写的设计为准。

## 2. 原始片段到基因表达

1. 从原始 FASTQ 开头读到结尾，检查 gzip 解码、双端同步、名称与端号、序列和质量长度。原始字节计算 SHA-256，防止质控期间更换输入。每个样本只接受一个文件对，另校验解压字节指纹。
2. [fastp](https://github.com/OpenGene/fastp) 双端重叠剪切，Q20、最多 40% 不合格碱基、最多 5 个 N、默认最短 50 bp。额外的全库接头推断已关闭。可用已确认的双端接头。普通文库不去重复，不合并双端。对实际 clean 文件再次完整读回，与 fastp JSON 按两条 read 对应一个 fragment 核对。
3. [STAR 参数说明](https://github.com/alexdobin/STAR/blob/master/source/parametersDefault)。使用一次构建的注释索引，固定单遍比对，不随批次重建剪接集合。允许检测未注释剪接，未设置强制去除所有非常规剪接的过滤。C15 可能涉及 [特殊剪接供体](https://pmc.ncbi.nlm.nih.gov/articles/PMC6123633/)，保留非常规比对不等同于已解决比对偏倚。核查 C15 已注释和非常规剪接支持、外显子分配率和代表基因。
4. STAR 输出包含未比对片段以及最多十处候选比对的全部位置。按名称排序，逐片段检查 NH 和 SAM flags。先判断是否有已报告比对，再区分跨物种候选、同物种多重比对、单端或异常配对、HOST 和 SYMB 唯一有效配对。要求双端均比对到同一 contig、正确配对、每端唯一，排除次要和补充比对等异常。六类之和应等于 clean 片段总数。STAR 因命中数过多而未报告具体位置时归为未比对，不能据可见跨物种数推断所有潜在交叉比对。原始 STAR 分类在 `star.txt` 中另存。
5. [featureCounts](https://subread.sourceforge.net/featureCounts.html) 使用 `-p --countReadPairs -B -C -t exon -g gene_id`。不启用允许多重比对、多基因重叠或分数计数的选项。每个片段最多计一次。`strand` 可为 0 非链特异、1 正向、2 反向。auto 对 0/1/2 各做一次计数。每个物种以正向分配数占正反分配和的比例投票，≥0.9 为正向，≤0.1 为反向，0.4–0.6 为非链特异。正反之和少于 `min_strand_fragments`（默认 1000）的物种不投票。无足够证据、证据矛盾或落在中间区间均停止。该启发式判断需与建库报告核对，跨批合并要求最终模式一致。
6. 对全部基因核对唯一性、集合、长度、非负整数等约束，验证 ΣCounts = Assigned，分配和所有未分配类别合计等于送入计数的有效片段数。真实的零计数保留零，缺基因直接报错。通过基因 ID 划分物种，不使用行号拼接表格。
7. R 在每份样本每个物种的完整基因集合上计算 `TPM = 10⁶ × (count / length_bp) / Σ(count / length_bp)`。Python 按基因复算，交付阶段 R 再回读。总和非零时 TPM 约为 100 万。整个物种总数为零时输出 NA 并阻止其进入 DESeq2。样本相关性取同一物种的 log₂(TPM+1) 计算 Pearson 相关，无法定义时标 NA，不据此自动剔除样本。

## 3. 功能注释

这一步需要离线注释来源。程序可接收已整理功能表或 eggNOG-mapper 的结果，不包含数据库、不自动联网推测功能，也不会从 FASTA 凭空生成 GO/KO。可使用对应版本的代表性蛋白序列在独立环境完成注释。请保存 protein FASTA、软件、数据库版本、日期、参数与哈希。一个基因有多个转录本时先确定代表蛋白，例如经注释支持的主转录本，缺少指定主转录本时按明确规则择取完整 CDS 对应的代表蛋白。

`--annotation` 目录内文件均为 UTF-8。仅对单个物种运行时另一物种的功能表可省略。

| 文件 | 列名，按顺序 | 说明 |
|---|---|---|
| `HOST.txt` 和 `SYMB.txt` | original_id、name、description、GO、KO、source | original_id 必须对应 `genes.txt` 同物种原始 gene ID，每基因一行。GO/KO 可用分号或逗号分隔，缺注释可留空 |
| `pathways.txt` | KO、pathway、name、level1、level2 | 每行一对 KO 与通路。KO 为 K 加五位数字，通路使用 ko 或 map 加五位数字，统一归入 ko 命名空间。使用合法取得的 [KEGG KO](https://www.kegg.jp/kegg/ko.html) 映射 |
| `go-basic.obo` | OBO 格式 | 采用与基因注释相容的 [GO 版本](https://geneontology.org/docs/download-ontology/)，保留版本标识 |

已有 eggNOG-mapper 注释时，另提供两列 `query`、`original_id` 的 TAB 映射文件，一基因一个代表蛋白。文件可包含没有命中的蛋白。命中表需含 `#query`、`Preferred_name`、`Description`、`GOs`、`KEGG_ko`。

```bash
python3 prepare.py emapper /data/dual/HOST.emapper.annotations /data/dual/annotation/HOST.txt --mapping /data/dual/HOST.proteins.tsv
python3 prepare.py emapper /data/dual/SYMB.emapper.annotations /data/dual/annotation/SYMB.txt --mapping /data/dual/SYMB.proteins.tsv
```

缺功能信息的基因保留表达值，注释字段为空。未知基因、重复功能行、失效或未知 GO 号及冲突通路名称会报错。GO 次级 ID 归并到主 ID，按同域 is_a 与 part_of 关系上溯。原始和传播后的注释各留一张长表。KO 及通路为多对多关系，某基因通过多个 KO 命中同一通路时只计一次。没有通路映射的 KO 仍保存在 Gene2KO 中。请检查 coverage.txt，映射不足时不应把空结果解释成无响应。

## 4. 差异检验与富集

- [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 按物种和比较分别拟合原始整数 Counts，采用常规 size factor 估计、负二项模型和 Wald 检验，BH 校正，禁止自动替换异常计数。若所有基因在至少一个样本中为零，默认归一化可能失败，需先查阅测序深度与样本组成，程序不自动切换方法。
- 预过滤要求至少与较小组样本数相同的样本达到 `min_count`（默认 10），不要求集中在同一组。先检验零效应假设，再按 `padj < fdr` 和 `|log₂FC| ≥ abs_log2fc` 筛选，默认 0.05 和 1。正值表示 treatment 上调。结果中的 LOW_COUNT、NO_PVALUE、NO_PADJ、NS、Up、Down 分别指低计数、缺 P、缺校正值、未达阈值、上调、下调。保留 NA 和全基因表。
- GO 与 KEGG 各自取具有有效校正 P 值且具有对应数据库映射的基因作[背景](https://geneontology.org/docs/go-enrichment-analysis/)。All、Up、Down 独立检验。成员数按背景交集计算，默认 `min_set=10`、`max_set=500`，包含边界。在同物种、同一比较、同一数据库、同一方向内校正，GO 在 BP、MF、CC 内各自构建背景并分别校正，结果位于各自的子目录。无命中项也纳入有目标基因时的校正。无可映射目标时输出空表和审计计数。
- 超几何上尾概率 P(X≥x)。x 为命中基因数，n 为目标列表与背景交集数，K 为条目在背景中的成员数，N 为背景总数。GeneRatio=x/n，BgRatio=K/N，RichFactor=x/K，FoldEnrichment=(x/n)/(K/N)。显著条目按 FDR 严格小于阈值筛选。属于常规过度代表检验，未校正基因长度导致的检出偏差。
- Level 2 约定三大 GO 根为第一级，直接 is_a 子类为第二级。按传播后的基因集合统计上下调数，允许同一基因进入多个分类并在每个分类内去重。这些是分类统计，不按富集显著性筛选。
- 交付验收由 `verify.R` 回读输出表，复核基因级 TPM、预过滤、有效 P 值的 BH 校正、方向子表成员和 GO/KEGG 命中数、上尾概率、显著集合。另核验未收敛清单无重复、占预过滤合格基因不超过 5%，且清单中的 ID 均为 NO_PVALUE。归档小包的 usable 必须与每物种已分配片段数是否大于零相符。它不重新估计 STAR 比对或 DESeq2 离散度。软件自检不能代替实验设计核对。
