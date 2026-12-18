# v4.3.0 版本说明与站点准备

## 目标

为同一水稻 MSU7 面板上的新定量性状提供独立、逐步执行的分析。新建批次只读取当批表型、独立面板、软件与参考资源。每个阶段只生成自己的输出，已有输出时停止。复用面板时不能提交 01、03。所有旧版程序和历史产物均可留在原处，运行本版无需切换到旧项目。

## 一次性站点准备

```bash
git clone --branch v4.3.0 https://github.com/zhongpengliu/gwas-946-40.git rice_gwas_v430_release
cd rice_gwas_v430_release
```

仓库提供源码、配置、虚构数据和测试。正式分型、实测表型、第三方工具、数据库均不随源码发布。请在有相应使用权限的站点准备资源。崖州湾默认读取 `~/population_snp/rice_gwas_resources_v430/`，站点参数见 [config.yaml](../config/config.yaml)。在其他站点复制为 `config/site.local.yaml`，更新路径和分区，在初始化时传入 `--site config/site.local.yaml`。执行路径避免空格、引号和 shell 特殊字符。

| 位置 | 必需内容 |
|---|---|
| `panel/Stage01_GenotypeQC` | 前缀对应的 final_clean 和 ldprune_30k 各一套 BED、BIM、FAM，final_clean 与 keep 两份 VCF.gz 及其 TBI，qc_metrics.json，03.variant_qc/variant_qc_stats.tsv |
| `panel/Stage03_StructureLD` | 五份协变量表、亚群表、kinship.sXX.txt 与配对的 kinship.ids.tsv、ld_decay.summary.tsv，启用 LD 图时还需 global_ldblock.done |
| `site/` | gwas.sif、plink、chrom.mapid、msu7 下的 FASTA 和 GFF3、fine-mapping-inf、ricepilaf 及其数据。启用 BLINK 时需 R_libs/GAPIT，BPEA 需整个程序目录及 runtime |
| 宿主机 | Linux、Slurm、Singularity、Python 3.10+、NumPy、SciPy、PyYAML、pysam，启用 LD 图时需 pdfinfo，建面板的 LD 图检查还需 Pillow。Snakemake 8 和 cluster-generic 插件。各工具依赖参见 [Stage00](../env/check_env.py) 和站点配置中的 Conda 环境及解释器 |
| 容器 | bcftools、PLINK、GEMMA、MAGMA、SnpEff、R 与 rMVP 等。按模型和建面板方式检查 EMMAX、LDBlockShow、ADMIXTURE、PopLDdecay 等 |

默认面板含 22 项。本版用 946 份材料重新建面板，质控后保留 926 份。可复用的文件合计约 70.5 GiB，其中 keep.vcf.gz 约 68.4 GiB。Stage01 采用分染色体快速压缩，分片和合并文件会同时存在，实测该阶段目录一度占用约 159 GiB。建面板时还需为原始输入、软件、数据库、其他分析结果和另存的面板留出空间。复用同一面板时无需为每个新批次再复制这 22 项。

面板文件列表和检查细节见 [panel.py](../workflow/scripts/stage03/panel.py)。面板中的文件不能用软链接指向外部项目。复用时检查必需文件、样本顺序、协变量、亲缘矩阵、BED 尺寸、BIM 行数及稀疏子集、QC 阈值与两个 VCF 索引的染色体端点。端点检查无法代替全文件核对。深度分析使用含原始分型信息的 keep.vcf.gz。亲缘矩阵必须随附计算时的真实样本顺序。

新建面板时提供有索引、按染色体排序的水稻 VCF（Chr1 至 Chr12）和每行一个材料 ID 的保留清单。每个清单 ID 在表型表中保留一行。样本是否进入面板由基因型清单和质控决定。以后可用 `--panel /path/to/runs/批次名/output` 复用，或把规定的文件按原相对路径实体复制到独立目录后再指定该目录。面板一经采用请只读保存。

Stage10 使用 MSU7 FASTA 和 GFF3 构建 SnpEff 数据库。该配置没有配套的独立 CDS 和蛋白序列，沿用 `-noCheckCds -noCheckProtein`。建库成功只能确认程序完成。解释功能变异之前，需在本批建库日志中核对目标转录本的结构警告、坐标调整，并用相匹配的参考序列复核。

## 分阶段并行策略

每次只提交一个阶段。不同性状有各自的目录和日志。可并行的计算优先用软件已有的线程参数，其次把相互独立的染色体、区间、模型或文件交给独立任务。线程和进程的上限取决于任务数和实际分到的 CPU。重复拟合、逐步选择、依赖上游输出的汇总和全局多重检验按原先的统计顺序进行。

| 阶段 | 并行单元 | 保留的依赖和检查 |
|---|---|---|
| 00 | 独立的软件实测和环境检查 | 所有必需检查通过后写出本批检查结果 |
| 01 | 按染色体提取与压缩，样本 QC 计算及作图，质控表分块读取，最终 VCF、LD 和有效位点数 | 固定样本与位点顺序，先汇总再应用全局阈值 |
| 02 | 各性状导出 | 样本按同一 FAM 对齐，保留性状各自的缺测 |
| 03 | 不同 K 的 ADMIXTURE、亲缘矩阵、PCA、分染色体 LD 和制图。LD 衰减默认同时计算 12 条染色体，按实际 CPU 数限流 | 只在相应输入完整后选择 K、导出协变量或汇总 LD |
| 04 | 按模型和性状提交。GEMMA 和 EMMAX 按染色体扫描。rMVP 多线程准备后分性状拟合。QC 表并发读取，图按性状和模型生成 | K、协变量、表型顺序在染色体间一致。GEMMA 检查分析人数及标记，EMMAX 核对空模型和位点顺序。rMVP 共享同一份基因型和 K |
| 05 | 分性状和模型。FarmCPU、Fast3 使用软件并行能力。BLUPmrMLM 可独立的扫描按染色体或标记分配 | BLINK 使用 Kansas，迭代和变量选择保持原顺序。方差拟合与证据规则不变 |
| 06 | 分性状、分模型，按分配的 CPU 调用多线程工具 | 每个性状的全局校正及收敛判断保持独立 |
| 07 | 共用基因注释，每个性状默认 12 个 MAGMA 进程，按染色体分批 | 合并前后核对基因集合、染色体、样本量和统计量。一个性状只做一次全基因组 BH |
| 08 | 按性状调度，并发读取位点质控和 BIM，PLINK 使用分配的线程 | 以完整证据生成共识区间，保留全局阈值和缺失敏感性分析 |
| 09 | SuSiE 按窗口分进程，局部 LD、主峰和条件分析按区间调度 | 窗口间隔离随机状态。按矩阵大小估算并发上限，密集窗口减少并发数，不裁掉标记。估算不等于进程总内存保证 |
| 10 | SnpEff 建库与各性状变异提取并行，按性状注释。RicePilaf 按区间分进程 | 每个进程隔离 SQLite 缓存。保留 SnpEff 的每性状统计报告 |
| 11 | 并发读取各证据来源、分基因检验及成对比较 | 先按原顺序合并，后进行性状内校正 |
| 12 | 分性状、分图作业，跨性状表并发读取 | 核对表头和批次信息。报告与清单等输入就绪才汇总 |
| 13 | 分性状读取并评估候选 | 按本批所有计划检验执行一次 BH，保留不可估计项 |
| 14 | 按区域分进程复核 | 固定原始分组和输出顺序 |

在 `gwas.py init` 时使用 `--magma-mode serial` 可改为一次全基因组 MAGMA 调用。`--gemma-mode serial` 可独立指定。两者默认均为 `chromosome`。Stage12 的 `run_manifest.json` 记录 `pipeline_version`、`magma_mode` 和 `gemma_mode`，实际并发数见各作业日志。小数据无可检验基因的染色体不会启动空进程。降低资源上限只会限制并发，串行对照请显式指定模式。

对照时固定输入、软件版本、随机种子、协变量和数学库线程数。先比样本和位点集合、顺序及原始统计量，再比校正和分级。不同数学库线程数或不同计算节点可能导致浮点尾数差异。应单独报告差异上限、效应方向和阈值两侧的变化。时间戳、目录和作业编号随批次变化。

## 本版应满足的检查

- 表型先校验列名、ID、数值、缺失码与有效人数。以面板内的实际观测分析，单列全缺失的材料仍可用于其他性状。若提交外部 H²，按性状名匹配。Stage04 的 GEMMA 和 Stage09 条件分析共用 Stage02 按 FAM 样本顺序写出的单列表型，通过 `-p` 读取并检查入组人数。这样能保留真实的 `-9` 观测。用 `-9` 标缺失时，在初始化指定 `--missing-code -9`。
- GEMMA 分片在软件正常退出、样本匹配、日志明确为 0 个受检位点且关联表只有表头时可参与合并。整批没有受检位点或缺失分片仍会报错。Stage04 的 EMMAX 和绘图日志用点号分隔模型与性状，区分 `emmax.cov_X` 和 `emmax_cov.X`。
- Stage03 和 Stage09 的 LD 图会检查命令退出状态和 PDF 页信息。Stage03 还检查 PNG。窗口不足两个位点标作 `INSUFFICIENT_SNPS`，不会计入成功图数。程序超时、命令失败或输出损坏时停止。若想查看跳过的区间，可查 Stage03 的 `global_ldblock.done` 和 Stage09 的 `ldblock_manifest.tsv`。
- Stage00 仅按已启用的工具和输入进行检查。EMMAX 用小数据实际运行，RicePilaf 在独立目录评分。共享数据目录可只读，缓存互不混用。
- 同一处定义模型开关与生效默认值。MAGMA 与 SuSiE 独立选择来源。EMMAX 用于精细定位时必须输出有效标准误。Stage12 记录研究范围、来源、可信集覆盖率、批次种子和面板种子。
- BLUPmrMLM 对单态、异常方差或效应记录原因并跳过。MAGMA 校正前拒绝不合法 P 值。有效输入沿用原算法与阈值。可信集成员标志采用 `In_CS`，以 `CS_Coverage` 标明覆盖率。
- BLUPmrMLM 用 gaston 返回的梯度与当前版本的默认容差判断方差分量收敛。REMMAX 需要 GMAT 日志有唯一的明确判定。未收敛或缺乏判据时，保留原始输出和诊断统计，停用相应证据。REMMAX 的显著性和探索性标志为 NA，不能解释为没有互作。Stage08 和 Stage12 读取同一份拟合记录，即使没有区间也可在汇总表中查看。
- Fast3 QTN 的迭代估计对数值原点敏感。同一批数据整体加减常数可能改变边界位点。Stage05 按 FAM 对齐后，用十进制数计算每个观测值与实测均值的差，再写入 Fast3 专用 `phe.csv`。缺测保持 NA，原始表、Stage02 输出、其他模型与 QEI 输入保持原值。Fast3 的种子、筛选参数和 LOD 阈值不变。重新运行的位点可能与直接传入原值时不同。
- Fast3 的 HE 回归替代、方差比迭代上限和变异系数非有限分别记为 `HE_FALLBACK`、`GAMMA_ITERATION_LIMIT` 和 `GAMMA_CV_NONFINITE`。这些提示需要复核。变异系数无法计算时，最终方差比仍可能是有限值。
- Fast3VmrMLM 3.0 在 HE 拟合失败或估计越界后均可能代入 50% 遗传力。两种日志都记录 `H2_DEFAULTED`。拟合值恰好为 0.5 时不会据此判定为代入。若出现代入或最终方差比非有限（`GAMMA_NONFINITE`），保留原始结果和诊断统计，清空进入共识的命中。Stage12 再次核验这条约束。
- Fast3 的初筛 P 值用于选择标记，正式 LOD 命中仍需独立证据。[方法论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC12281254/)介绍了分阶段筛选和多位点估计。在水稻面板的打乱表型对照中也会出现 LOD 命中。单次打乱不能校准假阳性率。解释依赖该模型的信号时，应检查样本结构、拟合诊断，并用独立材料或环境验证。
- 每次单独提交一个阶段，Snakemake 可在此阶段内并行。主控和子作业都不显式申请 Slurm 内存。结果目录或批次已存在时禁止覆盖。具体操作见 [README](../README.md)。

## 可选分析的输入

常规换表型可直接跳过本节。下列工具均需单独执行，不会自动触发 GWAS。它们在主流程以外，默认用 1 核。为独立作业分配 CPU 后，跨环境 BLUP 的第 6、7、8 个参数可填 `30 0.5 4`（最小配对人数、重复测量比例、并行性状家族数）。其余四个下游脚本可加 `--workers 4`，分别并行读取性状证据、扫描共享区间关联表、计算五折交叉验证或复核补充表。Excel 和 Matplotlib 的写入保持单一进程。

- 跨环境 BLUP 需要 R 的 lme4。输入依次为 `traits.tsv`（含 Taxa）、`rules.csv`、`metadata.tsv`（含 Taxa、亚种）、`summary.csv` 和全新目录。规则表需含 family_id、output_col、included_traits、scale_mode、near_duplicate_warning。环境列用分号连接，缩放方式为 raw 或 zscore。汇总表含 trait、prefix、missing_rate_clean、n_uniq、R2_subpop。可选 representative 以 TRUE 标记预先指定的代表列。先检查重叠、拟合、遗传力，再选择输出。原有高稳定性和中稳定性判据分别要求至少 600 和 450 份材料，小群体不适用这些推荐门槛。
- `workflow/scripts/downstream/` 中的已知基因整合需要有“汇总”工作表的 Excel 文件。共享区间分析和育种方向汇总使用本批整合表。后者还需 Taxa、亚种、品种名、Z编号 和显式指定的性状方向，籼粳频率比较采用 Indica 和 Japonica。工具使用 openpyxl、pandas、matplotlib 等。执行各脚本的 `--help` 查看参数，常规的候选表无需这些额外输入。
- Stage05 正式 BLUPmrMLM 扫描必须提供逐标记的 `Status` 和全表一致的 `Variance_Fit`。仅在单独读取原生 mrMLM 格式时使用 `standardize_blupmrllm.py --original-mrmlm`，该格式无法提供完整的不可估计原因和方差拟合判定。工作流不会自动切换格式。

## 范围与验证

主入口覆盖 00 至 14。跨环境 BLUP 和带外部已知基因表的汇总为独立的可选分析，需额外提供研究设计和数据。默认不假定性状方向、研究大小或目标基因。项目特定的论文包、固定表型清洗和整批提交脚本只在历史版本保留。

```bash
python3 -m unittest discover -s tests -v
```

执行完整测试需要 openpyxl 等测试依赖。缺少 R、PLINK、GEMMA、bcftools 或 Snakemake 等工具时，部分测试会跳过，需核对最后的跳过数。图形测试还用到 R 的 data.table、CMplot、ggplot2，以及 Python 的 Pillow 和命令行工具 pdftotext。建议在计算节点用合成表型检查两个批次，分别涵盖建面板与复用、带信号与空结果、可选模型、同前缀性状名、缺测和不完整输入。再用实际面板核对入组人数与输出。仅预览任务图不能确认实际软件兼容或结果正确。
