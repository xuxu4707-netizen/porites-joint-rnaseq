# 澄黄滨珊瑚与 C15 联合转录组分析

> 当前稳定版为 [v1.0.0](RELEASE.md)。首次部署请先核验版本和运行环境，只用合成数据测试。

本项目用于双端、常规 bulk RNA-seq。宿主与 C15 共用一个 STAR 参考索引，表达量、差异检验和富集分析分别计算。整个项目独立于此前的重测序、蛋白质组和其他实验。仓库没有真实样本、分组、比较、研究数据或服务器凭据。

**初次审阅请先运行合成测试。** 已按 4 核 24 GB VPS 配置，尚未实测。真实分组、链方向、正式阈值及参考注释版本待核对。真实数据准备见 [Drive 文件清单](RELEASE.md#drive)。请先阅读 [VPS 部署与分批运行](DEPLOY.md)、[输入和分析细则](METHODS.md) 与 [测试和审查清单](TESTING.md)。仓库不连接服务器，不会在克隆后自动运行。GitHub Actions 仅使用临时生成的模拟数据。

## 1. 程序结构

| 入口或模块 | 用途 |
|---|---|
| `rna.py` | 命令行、工作目录锁、输入身份检查、分批处理及交付 |
| `prepare.py` | 有明确父子关系的 GFF3 转外显子 GTF，或从已有 eggNOG-mapper 结果生成注释表 |
| `reference.py` | 给两套序列、基因和转录本添加前缀，计算非重复外显子长度，建立 STAR 索引 |
| `mapping.py`、`tpm.R` | 全文件双端检查、fastp、STAR、片段归属、featureCounts、按物种计算 TPM |
| `core.py` | SHA-256、表格及字段校验、内存和空间预检、阶段提交 |
| `report.py`、`de.R` | 跨批样本矩阵、Excel 输出、配对或独立样本 DESeq2 分析 |
| `annotation.py` | GO 分层、KO 通路映射、超几何检验和 BH 校正 |
| `verify.R` | 从交付表重新计算 TPM、低表达资格、BH、GO 和 KEGG 统计 |
| `archive.py` | 将已验收单元复制到新的挂载目录，回读比对哈希 |
| `tests/` | 单元与故障测试、完整 Linux 双物种模拟 |
| `config/` | 参数默认值、只含表头的分组与比较模板 |

## 2. 最短上手路径

完整依赖见 [DEPLOY.md](DEPLOY.md)。先在 Linux 的仓库根目录运行下列命令。它们无需实验文件。

```bash
python3 -m unittest discover -s tests -v
python3 tests/simulate.py
python3 rna.py --help
```

下列为将来开展实际分析的命令模板，本项目尚未执行。工作目录必须独立于 Git 仓库。以 `/data/dual` 为示例，路径可自行替换。配置文件应复制到工作区调整，避免把私人样本表提交到仓库。

```text
/data/dual/
  settings.json
  source/
    HOST.fa       HOST.gtf
    SYMB.fa       SYMB.gtf
  incoming/
    <样本ID>_R1.fq.gz
    <样本ID>_R2.fq.gz
  annotation/     # 只有加注释和做富集时才需要
    HOST.txt      SYMB.txt
    go-basic.obo  pathways.txt
  design/         # 只有 compare 才需要
    samples.tsv   contrasts.tsv
  work/           # 程序创建
```

```bash
D=/data/dual
RNA=(python3 rna.py --work "$D/work" --config "$D/settings.json")
"${RNA[@]}" reference --source "$D/source"
"${RNA[@]}" batch --raw "$D/incoming"
"${RNA[@]}" verify
"${RNA[@]}" merge --name snapshot_01
"${RNA[@]}" verify --delivery snapshot_01
```

以上为 Bash 数组语法。每次打开新终端需重新定义 `D` 和 `RNA`。`--work`、`--config` 在子命令前。若只想做某几个已到齐的样本，在 `batch` 或 `merge` 后加 `--ids ID1 ID2`，也可以只指定一份。两张分组表保持空白时，上述操作仍可用。

## 3. 各入口和分批行为

| 子命令 | 输入及行为 |
|---|---|
| `reference --source DIR` | 建索引一次。对相同内容重复调用会验证已有产物，拒绝覆盖不一致的参考 |
| `batch --raw DIR [--ids ...]` | 只识别当前目录完整 R1/R2 对，串行执行。未提供任何 FASTQ 的其他样本不构成限制 |
| `verify [--ids ...]` | 核验参考和已完成小包，检查混用版本、重复数据和基因集合。不会自动验证已离线的中间 BAM |
| `merge --name LABEL [--ids ...] [--annotation DIR]` | 汇总所选已验证小包，默认所有已完成小包，标为 partial_snapshot。用 --plan 指定与样本模板同格式的完整计划表时检查 ID 集合并按计划排序。默认不依赖分组表。无功能注释仍可交付表达矩阵 |
| `compare --name LABEL --contrast ID --samples FILE --comparisons FILE --annotation DIR` | 只要求所选比较的两个组完整。按分组表中的顺序重建原始矩阵，每个对比独立建模、富集 |
| `verify --delivery LABEL` | 比对整个已发布批次的文件清单及 SHA-256，检查交付后是否损坏 |

`merge` 和 `compare` 支持 `--species HOST`、`--species SYMB` 或默认 `both`。如果某个样本 C15 总计数为零，保留该物种的 NA、先调查原因；宿主可单独分析。程序不替用户删样或决定生物学重复。

新增样本可以放入原目录或全新的来样目录。已完成样本先核对原始压缩字节哈希、版本和包内证据，复用存档解压指纹，验证通过才跳过；新样本仍计算两种指纹。缺一端时跳过并报告，继续处理其他完整样本，批次最终以非零状态提醒核查。`merge` 只汇总成功小包，不能将某次汇总视作所有计划样本都已到齐的证明。使用新标签生成另一版交付，不覆盖快照。

## 4. 交付位置

每次交付只取 `work/deliveries/<LABEL>/tables/`。运行日志、成功标记、参考、BAM 和中间 JSON 在其他目录。程序不制作图件，不输出 RPKM 或 FPKM。Excel 为常用矩阵和差异表，TXT 为带表头的 UTF-8 制表符分隔文件，保留完整精度和可机读映射。

| 目录 | 主要内容 |
|---|---|
| `00.Project_Info` | 样本、参数、输入身份、版本、基因及转录本 ID 映射、表格哈希清单（不含清单自身） |
| `01.Data_QC` | 质控前后片段数、Q20/Q30、GC、碱基量、接头剪切量 |
| `02.Joint_Mapping` | STAR 指标、剪接汇总、片段归属、物种分配率和 featureCounts 分类 |
| `03.Host`、`04.Symb_C15` | 两物种各自的表达矩阵、样本相关性、注释和以下差异结果 |
| `01.Expression`、`02.Annotation` | Counts、TPM、带注释 TPM、基因信息、GO/KO/Pathway 长表与注释覆盖率 |
| `03.DEG/<ID>` | 全基因统计、size factors、DEG 统计、TPM DEG、含原始计数和功能的差异表、上下调子表 |
| `04.GO/<ID>` | All、Up、Down 的全量与显著结果、命中基因、上下调 Level 2、背景及统计摘要 |
| `05.KEGG/<ID>` | All、Up、Down 的全量与显著结果、KOanno.pathway 映射、命中基因、背景及统计摘要 |
| `05.Quality_Check` | 链方向、原始文件指纹、各物种可用性和独立复核表 |

`DEG.Clusters/`、`KOanno.pathways.zip` 属于尚未收到的旧结果示例。本项目没有假定其内容或产生聚类图。收到后应逐项核对真实表格的 ID、列定义和来源，仅保留有效数据表。当前 KEGG 映射表由输入注释独立生成。

## 5. 接手边界

- 样本分组和比较组合保持空白。旧实验的样本 ID、分组、阈值和处理方向均未写入。
- 试运行成功只能证明已测试环境下的实现满足合成预期。不能替代配套参考版本、建库信息、宿主及共生藻注释覆盖度的检查。
- 真实 VPS 尚未部署，未开始真实数据计算。需要实际部署时，请先核验平台架构、内存及可用磁盘，运行相同的模拟测试。
- 代码、注释和数据版本要分别保留。私有仓库访问授权由仓库所有者管理，禁止把 token、私钥或原始数据放进问题、日志或提交。
