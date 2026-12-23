# VPS 部署、分批运行与恢复

> 当前稳定版为 [v1.0.0](RELEASE.md)。首次部署请先核验版本和运行环境，只用合成数据测试。

## 1. 交给 Grok Bot 或服务器操作者的任务边界

先在目标机完成环境检查、锁定代码版本、仅运行合成测试，记录可用内存、磁盘、CPU 架构、软件版本、退出码和测试摘要。当前没有授权启动真实实验。不要把旧项目的样本、配置、工作目录、FASTQ 或分组拷入本项目。实际分组和比较将单独提供。

仓库是私有的。使用已有的只读仓库权限或仓库专用的只读部署密钥。请勿在聊天、README、命令行 URL 或提交里写令牌。示例使用已配置 GitHub SSH 身份的 Linux 终端。

```bash
uname -m
cat /etc/os-release
nproc
free -h
df -h
git clone git@github.com:xuxu4707-netizen/porites-joint-rnaseq.git
cd porites-joint-rnaseq
git switch --detach v1.0.0
git rev-parse HEAD
git status --short
```

存档实际使用的 commit。所有批次共用这一版代码。切换代码前先核对历史数据和下游是否可复用，不要在运行中的目录更新代码。

## 2. 安装与核验

已验证的持续集成环境为 Ubuntu 24.04 x86_64。Oracle Ampere A1 常见架构为 aarch64。先查看该主机实际架构与包候选版本。不要在 ARM 主机运行 x86 可执行文件。Ubuntu 提供 [rna-star 包信息](https://packages.ubuntu.com/noble/rna-star)。下面使用系统 Python 和发行版包，避免将 Bioconductor 和系统 R 分散到不同环境。

```bash
sudo apt-get update
apt-cache policy rna-star subread samtools fastp r-base-core r-bioc-deseq2 python3-scipy python3-openpyxl
sudo apt-get install --no-install-recommends git gzip rna-star subread samtools fastp r-base-core r-bioc-deseq2 python3-openpyxl python3-scipy
/usr/bin/python3 --version
/usr/bin/python3 -c 'import scipy, openpyxl; print(scipy.__version__, openpyxl.__version__)'
STAR --version
featureCounts -v
samtools --version
fastp --version
Rscript --vanilla -e 'print(sessionInfo()); print(packageVersion("DESeq2"))'
/usr/bin/python3 -m unittest discover -s tests -v
/usr/bin/python3 tests/simulate.py
```

如果某个软件包在目标架构无候选版本，暂停在环境准备阶段。改用该平台原生受支持的发行版或编译环境后重新测试。Python 至少 3.10，建议 3.12。使用独立 Python 环境时可用 `python3 -m pip install -r requirements.txt` 安装两个 Python 依赖。R 还需 DESeq2，Linux 还需上述比对及计数程序。单独装 Python 依赖无法运行全部流程。新版本请用独立工作根目录，不复用试验版产生的小包。

检查 `SIMULATION PASS` 且退出码为 0。只有模拟测试可在没有实验元数据的情况下做完整测试。示例中的 A、B 和 S0–S5 都是随机模拟标签。

## 3. 资源配置

将 `config/settings.json` 复制到仓库外独立路径。下表数值属于保守起点，不代表已经测得该 VPS 或两个真实基因组的资源需求。名称中的 gb 按 GiB 计算，mb 按 MiB 计算。

| 字段 | 初始值 | 作用 |
|---|---:|---|
| threads | 4 | 一次处理一个样本，工具内部多线程 |
| memory_gb | 24 | 内存预检上限，取它和系统可用量的小值，再减预留 |
| reserve_gb | 4 | 留给操作系统和其他进程 |
| min_free_gb | 10 | 额外磁盘余量，不含估算的本阶段新增文件 |
| sort_mb_per_thread | 384 | samtools 名称排序每线程内存参数 |
| exclude_span_only | false | 仅用于建库读取 GTF 时排除已审阅的孤立基因跨度。单独的 GFF3 转换使用命令行开关，详见 METHODS.md |
| sa_index_nbases | 13 | STAR 索引前缀长度上限，小基因组按长度自动下调 |
| sa_sparse | 2 | STAR 后缀数组稀疏度。内存紧张可在新工作区试 3 或 4，需重建索引并比较模拟结果 |
| read_length | 150 | 主要原始读长，建索引时 sjdbOverhang 取该值减一 |
| min_length | 50 | fastp 剪切后最短读长。需按实际读长调整 |
| adapter_r1、adapter_r2 | 空字符串 | 默认双端重叠剪切。指定时两端一起填写已知 ACGT 序列，至少 8 bp |
| strand | "auto" | 自动比较三种模式，确认建库后可手工锁为整数 0、1、2 |

程序读取 Linux MemAvailable 和可见的 cgroup 限制，索引构建使用 STAR 内存参数，正式比对检查索引主要文件之和加 2 GiB。STAR 输出未排序 BAM，结束后再用 samtools 按片段名排序，减少峰值重叠。分批能减少并发和当批存储需求，不能消除 STAR 索引驻留成本。内存预检并非对进程 RSS 的强制上限，磁盘估算也不能保证最坏情况下空间足够。完整扫描 FASTQ 和哈希回读均会产生额外 I/O。首次获准试跑后建议用 `/usr/bin/time -v` 记录峰值，再决定资源参数。

内存不足时先关闭其他任务、下调线程数和排序内存。建索引可移到较大内存的同架构环境，随后原样复制整个 `reference/` 并在目标机检验。两端 STAR 版本必须相同。若索引本身超过运行预算，应换资源足够的机器。不能通过取消完整性检查来规避限制。

## 4. 将来分批运行

以下命令仅供获得真实数据运行许可后使用。假设工作盘挂在 `/data/dual`。清单、原始数据、运行目录和分析代码分开管理。不要在名称有空格的工作路径、同步云盘或网络挂载内直接跑 STAR。

```bash
D=/data/dual
mkdir -p "$D"/{source,incoming,annotation,design,logs,work}
cp -n config/settings.json "$D/settings.json"
cp -n config/samples.tsv config/contrasts.tsv "$D/design/"
RNA=(/usr/bin/python3 rna.py --work "$D/work" --config "$D/settings.json")
"${RNA[@]}" reference --source "$D/source"
"${RNA[@]}" batch --raw "$D/incoming" --ids SAMPLE_ID
"${RNA[@]}" verify --ids SAMPLE_ID
"${RNA[@]}" merge --name first_library --ids SAMPLE_ID
```

每份文库一对 `ID_R1.fq.gz` 和 `ID_R2.fq.gz`，也支持 `.fastq.gz`。将 SAMPLE_ID 换为真实 ID。上传期间用不匹配的临时扩展名，校验后再就位。另支持 _1/_2 及 _R1_001/_R2_001 命名。仅识别指定目录的直接子文件。不同 Lane 需先按相同顺序正确合并双端数据，不能作为额外生物学重复。

无须按固定次序上传。第二批可直接改来样目录，前一批 FASTQ 不必在线。以下示范使用新的批次目录，进程退出状态单独保存在日志目录。

```bash
tag=$(date -u +%Y%m%dT%H%M%SZ)
export LOG_RC="$D/logs/$tag.exit"
nohup bash -c '"$@"; rc=$?; echo "$rc" > "$LOG_RC"; exit "$rc"' \
  _ "${RNA[@]}" batch --raw "$D/incoming_next" \
  > "$D/logs/$tag.log" 2>&1 < /dev/null &
echo "$!" > "$D/logs/$tag.pid"
```

退出码记录在 `$D/logs/$tag.exit`，0 表示命令成功结束。用 `tail -n 50` 查看日志。单个工作根目录有互斥锁，不并发启动同一目录中的另一个命令。

全部计划样本小包备齐后，可按需要分次生成新快照。`compare` 读取分组表而非文件名前缀，`CONTRAST_ID` 对应比较表第一列。每次指定独立名称，方向是 treatment 相对于 control。

```bash
"${RNA[@]}" verify
"${RNA[@]}" merge --name all_expression --annotation "$D/annotation"
"${RNA[@]}" compare --name comparison_01 --contrast CONTRAST_ID \
  --samples "$D/design/samples.tsv" --comparisons "$D/design/contrasts.tsv" \
  --annotation "$D/annotation"
"${RNA[@]}" verify --delivery comparison_01
```

## 5. 工作目录与恢复

- `reference/` 包括联合 FASTA、外显子 GTF、ID 表、STAR 索引和哈希记录。
- `samples/<ID>/clean` 保存双端 clean FASTQ 和 fastp 统计。`align` 保留原始 STAR BAM、供计数的名称分组 BAM、QC 和日志。成功检查后移除冗余名称排序临时副本。BAM 并非坐标排序的浏览器轨道，若需浏览请在工作单元之外另存排序副本。
- `counts` 保存计数原件、模式选择与输入表。`tpm` 保存表达表和日志。`packs/<ID>` 是跨批合并所需小包。`deliveries/<LABEL>/tables` 为最终文件。
- 每阶段写独立 `.partial-随机编号` 目录，运行、校验、散列成功才写 `OK.json` 并改名。中断后检查末尾日志、磁盘和内存，修复环境后重复同一命令。中断目录不会被当作成功。原始输入、完整 BAM 和失败现场均不自动删除。
- 如果已发布目录哈希或参数不符，拒绝覆盖。先找出变更来源，从经过核验的备份恢复，或另建工作目录。只有未发布的失败阶段会重建。保留相同名称的旧结果时请勿强行改写 OK 文件。
- 索引依据 reference.py、core.py、exclude_span_only、读长、参考文件、STAR、稀疏度及前缀长度校验。下游富集代码变动不再使索引失效。已验收 auto 小包允许锁定为原先实际选中的链方向。改变 DE 阈值只需另取交付名称。重新构建的同序列索引不一定有相同运行记录，跨机器请复制原始已验收 reference。

## 6. 归档与 Drive

已挂载的盘可用以下命令逐单元复制。目标父目录须已存在，目标目录须尚不存在。程序只复制，不自动上传、不删除本地数据。对挂载盘的回读不能证明云端同步已经结束。

```bash
python3 archive.py --work "$D/work" --unit packs/SAMPLE_ID --to /mnt/archive/packs/SAMPLE_ID
python3 archive.py --work "$D/work" --unit samples/SAMPLE_ID/align --to /mnt/archive/align/SAMPLE_ID
```

若以后使用已授权的 rclone Drive remote，可在明确目标后使用以下方式，另存到未用过的归档前缀。先做小包试传。`--download` 会产生完整回读流量。

```bash
src="$D/work/packs/SAMPLE_ID"
remote="drive:RNA_archive/UNIQUE_RUN/packs/SAMPLE_ID"
rclone copy "$src" "$remote" --immutable --transfers 1 &&
rclone check "$src" "$remote" --download
```

完整恢复至少需要原版代码、配置、整个 reference 和要合并的各个 packs。恢复到新工作根目录的同名路径后先执行 `verify`。若需更换计数条件，还需保存相应 BAM、FASTQ 及上游中间产物。离线小包能支持原口径的矩阵和差异分析，不能替代重比对所需的原始证据。
