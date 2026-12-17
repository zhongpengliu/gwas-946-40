# v4.2.0 版本说明与站点准备

## 目标

为同一水稻 MSU7 面板上的新定量性状提供独立、逐步执行的分析。新建批次只读取当批表型、独立面板、软件与参考资源。每个阶段只生成自己的输出，已有输出时停止。复用面板时不能提交 01、03。所有旧版程序和历史产物均可留在原处，运行本版无需切换到旧项目。

## 一次性站点准备

```bash
git clone --branch v4.2.0 https://github.com/zhongpengliu/gwas-946-40.git rice_gwas_v4_2_0
cd rice_gwas_v4_2_0
```

仓库提供源码、配置、虚构数据和测试。正式分型、实测表型、第三方工具、数据库均不随源码发布。请在有相应使用权限的站点准备资源。崖州湾默认读取 `~/population_snp/rice_gwas_resources_v420/`，站点参数见 [config.yaml](../config/config.yaml)。在其他站点复制为 `config/site.local.yaml`，更新路径和分区，在初始化时传入 `--site config/site.local.yaml`。执行路径避免空格、引号和 shell 特殊字符。

| 位置 | 必需内容 |
|---|---|
| `panel/Stage01_GenotypeQC` | 前缀对应的 final_clean 和 ldprune_30k 各一套 BED、BIM、FAM，final_clean 与 keep 两份 VCF.gz 及其 TBI，qc_metrics.json，03.variant_qc/variant_qc_stats.tsv |
| `panel/Stage03_StructureLD` | 五份协变量表、亚群表、kinship.sXX.txt 与配对的 kinship.ids.tsv、ld_decay.summary.tsv，启用 LD 图时还需 global_ldblock.done |
| `site/` | gwas.sif、plink、chrom.mapid、msu7 下的 FASTA 和 GFF3、fine-mapping-inf、ricepilaf 及其数据。启用 BLINK 时需 R_libs/GAPIT，BPEA 需整个程序目录及 runtime |
| 宿主机 | Linux、Slurm、Singularity、Python 3.10+、NumPy、SciPy、PyYAML、pysam、openpyxl、Snakemake 8 和 cluster-generic 插件。各工具依赖参见 [Stage00](../env/check_env.py) 和站点配置中的 Conda 环境及解释器 |
| 容器 | bcftools、PLINK、GEMMA、MAGMA、SnpEff、R 与 rMVP 等。按模型和建面板方式检查 EMMAX、LDBlockShow、ADMIXTURE、PopLDdecay 等 |

面板文件列表和检查细节见 [panel.py](../workflow/scripts/stage03/panel.py)。默认 22 项，约 55.6 GiB，另需软件、数据库和分析空间。面板中的文件不能用软链接指向外部项目。复用时检查必需文件、样本顺序、协变量、亲缘矩阵、BED 尺寸、BIM 行数及稀疏子集、QC 阈值与两个 VCF 索引的染色体端点。端点检查无法代替全文件核对。深度分析使用含原始分型信息的 keep.vcf.gz。亲缘矩阵必须随附计算时的真实样本顺序。

新建面板时提供有索引、按染色体排序的水稻 VCF（Chr1 至 Chr12）和每行一个材料 ID 的保留清单。每个清单 ID 在表型表中保留一行。样本是否进入面板由基因型清单和质控决定。以后可用 `--panel /path/to/runs/批次名/output` 复用，或把规定的文件按原相对路径实体复制到独立目录后再指定该目录。面板一经采用请只读保存。

Stage10 使用 MSU7 FASTA 和 GFF3 构建 SnpEff 数据库。该配置没有配套的独立 CDS 和蛋白序列，沿用 `-noCheckCds -noCheckProtein`。建库成功只能确认程序完成。解释功能变异之前，需在本批建库日志中核对目标转录本的结构警告、坐标调整，并用相匹配的参考序列复核。

## 本版应满足的检查

- 表型先校验列名、ID、数值、缺失码与有效人数。以面板内的实际观测分析，单列全缺失的材料仍可用于其他性状。若提交外部 H²，按性状名匹配。Stage04 的 GEMMA 和 Stage09 条件分析共用 Stage02 按 FAM 样本顺序写出的单列表型，通过 `-p` 读取并检查入组人数。这样能保留真实的 `-9` 观测。用 `-9` 标缺失时，在初始化指定 `--missing-code -9`。
- Stage00 仅按已启用的工具和输入进行检查。EMMAX 用小数据实际运行，RicePilaf 在独立目录评分。共享数据目录可只读，缓存互不混用。
- 同一处定义模型开关与生效默认值。MAGMA 与 SuSiE 独立选择来源。EMMAX 用于精细定位时必须输出有效标准误。Stage12 记录研究范围、来源、可信集覆盖率、批次种子和面板种子。
- BLUPmrMLM 对单态、异常方差或效应记录原因并跳过。MAGMA 校正前拒绝不合法 P 值。有效输入沿用原算法与阈值。可信集成员标志采用 `In_CS`，以 `CS_Coverage` 标明覆盖率。
- BLUPmrMLM 用 gaston 返回的梯度与当前版本的默认容差判断方差分量收敛。REMMAX 需要 GMAT 日志有唯一的明确判定。未收敛或缺乏判据时，保留原始输出和诊断统计，停用相应证据。REMMAX 的显著性和探索性标志为 NA，不能解释为没有互作。Stage08 和 Stage12 读取同一份拟合记录，即使没有区间也可在汇总表中查看。
- Fast3 QTN 的迭代估计对数值原点敏感。同一批数据整体加减常数可能改变边界位点。Stage05 按 FAM 对齐后，用十进制数计算每个观测值与实测均值的差，再写入 Fast3 专用 `phe.csv`。缺测保持 NA，原始表、Stage02 输出、其他模型与 QEI 输入保持原值。Fast3 的种子、筛选参数和 LOD 阈值不变。重新运行的位点可能与直接传入原值时不同。
- Fast3 将 HE 回归替代、迭代上限和遗传力代入分别记录为 `HE_FALLBACK`、`GAMMA_ITERATION_LIMIT` 和 `H2_DEFAULTED`。前两项需要复核，第三项会阻止命中进入共识。原始扫描与模型日志保留在本批目录。
- 每次单独提交一个阶段，Snakemake 可在此阶段内并行。主控和子作业都不显式申请 Slurm 内存。结果目录或批次已存在时禁止覆盖。具体操作见 [README](../README.md)。

## 可选分析的输入

常规换表型可直接跳过本节。下列工具均需单独执行，不会自动触发 GWAS。

- 跨环境 BLUP 需要 R 的 lme4。输入依次为 `traits.tsv`（含 Taxa）、`rules.csv`、`metadata.tsv`（含 Taxa、亚种）、`summary.csv` 和全新目录。规则表需含 family_id、output_col、included_traits、scale_mode、near_duplicate_warning。环境列用分号连接，缩放方式为 raw 或 zscore。汇总表含 trait、prefix、missing_rate_clean、n_uniq、R2_subpop。可选 representative 以 TRUE 标记预先指定的代表列。先检查重叠、拟合、遗传力，再选择输出。原有高稳定性和中稳定性判据分别要求至少 600 和 450 份材料，小群体不适用这些推荐门槛。
- `workflow/scripts/downstream/` 中的已知基因整合需要有“汇总”工作表的 Excel 文件。共享区间分析和育种方向汇总使用本批整合表。后者还需 Taxa、亚种、品种名、Z编号 和显式指定的性状方向，籼粳频率比较采用 Indica 和 Japonica。工具使用 openpyxl、pandas、matplotlib 等。执行各脚本的 `--help` 查看参数，常规的候选表无需这些额外输入。
- Stage05 正式 BLUPmrMLM 扫描必须提供逐标记的 `Status` 和全表一致的 `Variance_Fit`。仅在单独读取原生 mrMLM 格式时使用 `standardize_blupmrllm.py --original-mrmlm`，该格式无法提供完整的不可估计原因和方差拟合判定。工作流不会自动切换格式。

## 范围与验证

主入口覆盖 00 至 14。跨环境 BLUP 和带外部已知基因表的汇总为独立的可选分析，需额外提供研究设计和数据。默认不假定性状方向、研究大小或目标基因。项目特定的论文包、固定表型清洗和整批提交脚本只在历史版本保留。

```bash
python3 -m unittest discover -s tests -v
```

缺少 R、PLINK、GEMMA、bcftools 或 Snakemake 等工具时，部分测试会跳过，需核对最后的跳过数。图形测试还用到 R 的 data.table、CMplot、ggplot2，以及 Python 的 Pillow 和命令行工具 pdftotext。建议在计算节点用合成表型检查两个批次，分别涵盖建面板与复用、带信号与空结果、可选模型、同前缀性状名、缺测和不完整输入。再用实际面板核对入组人数与输出。仅预览任务图不能确认实际软件兼容或结果正确。
