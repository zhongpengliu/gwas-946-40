# Stage15 绘图与汇总

在仓库根目录操作。每条命令只处理一个已完成的批次，结束后停止。首次使用时，先确认 [Stage00–14](../README.md#3-单独提交每个阶段) 已成功。当前的 Stage13 负责候选检验校正，Stage14 复核分级稳定性。旧分析中独立绘图的功能集中在这里。

## v4.9.1 的重绘规则

按来源 `pipeline_version` 查看中英文 Methods。v4.8.0 从收敛窗口汇总证据，v4.8.1 按该版证据优先规则选窗，v4.9.x 才按基因中点到窗口内部切口的净距选主窗。重绘不重新选窗，不替换源批次候选和 q 值。S1 中 `REMMAX_Hub_Warn=NOT_RECORDED` 表示原批次没有记录，比例写为 `NA`。新批次的 `NOT_ESTIMABLE` 和 `DISABLED` 分别表示不可估计和未启用。

`--loci` 接受常用名称和源批次 `chrom_map` 中的自定义名称。优先按完整 FASTA 的边界检查。旧批缺 FASTA 时先读取 BIM，在默认长度基础上扩至最远标记，再检查手工区间。这个上界只供绘图，不能证明组装总长。

## v4.8.0 的新增交付

S1 记录高密度面板实际大小、阈值、BLINK 命中数、MLMM 搜索范围、最优步及三类标记数。核对方法见[版本说明](release-4.8.0.md)。默认 Fast3 关闭，不能把去除 Fast3 前后无变化列为稳健性的依据。绘图仍按 Stage04 单标记结果显示峰高，由 Stage08 的多模型证据决定区间标注。高密度多位点面板的阈值只用于该面板的候选筛选。

## v4.7.0 的新增交付

S1 汇总测量警告、Fast3 尺度复核、单倍型复核数量和跨染色体 LD 覆盖。S2、S3 增列模型移除、重建重叠、严格门槛和缺失复核。原始候选检验和 BH 校正行保持不变。诊断表位于 `10_Supplement/Diagnostics/`，详见 [解释说明](release-4.7.0.md)。选择部分性状时，诊断工作簿仅展示入选性状，S1 计数仍基于原批次。旧来源不生成当时未采集的诊断。

## 同一面板换表型

依照 README 初始化新批次、逐阶段运行到 14。部署过的固定面板可直接执行下面这一条。

```bash
sbatch --cpus-per-task=4 slurm/stage.sbatch height_01 15
```

检查 `sacct` 的退出码和 `slurm-作业号.out` 末尾的 `Stage 15 completed`。在 `figures/height_01/` 打开 `00_Index.html`，打开 `00_Selected_Traits_QTL_Summary.xlsx` 查看本次选择的性状、具有可用峰的不同区间数和分模型峰。再用 `00_Run_Manifest.md` 确认模型、有效样本、分级与校正范围。图、表、说明可整目录复制。输出已存在会停止。重新出图时换 `--job-name`，或用 `--out-dir` 指向新目录。失败后留下的部分文件应保留并核查日志。

### 只重画一部分

```bash
# 显示本批实际列名与从 1 开始的序号
python3 gwas.py step height_01 15 --list-traits
```

```bash
# 同一性状对齐核查同类模型，单幅主图使用 GEMMA
sbatch --cpus-per-task=2 slurm/stage.sbatch height_01 15 --job-name height_review \
  --plots manhattan,model_compare --traits Height --model gemma_lmm --label-style number
```

```bash
# 仅查看指定位置。坐标为示例，请替换成实际感兴趣的位置
sbatch slurm/stage.sbatch height_01 15 --job-name height_detail \
  --traits Height --plots locus --auto-top-loci 0 --loci Height:Chr2:12000000:100
```

### 读取已完成的历史批次

```bash
# 方式 A：直接用本机绘图 Python（含 openpyxl 与 pysam）启动
/path/to/plot-env/bin/python3 gwas.py step height_archive 15 \
  --source-run /path/to/project/runs/height_archive --job-name height_archive_all --all-loci --local 4

# 方式 B：经 Slurm 提交时显式传入本地可信 --site（使用本地 site 的 plot_python，绝不执行外部归档声明的程序）
sbatch --cpus-per-task=4 slurm/stage.sbatch height_archive 15 \
  --source-run /path/to/project/runs/height_archive --site /path/to/site.yaml --job-name height_archive_all --all-loci
```

`--source-run` 指向原始批次根目录。该目录、原面板、GFF3 及相关结果需保留在登记位置。支持读取 v4.4.0、v4.5.0、v4.6.0、v4.6.0-rc.2、v4.7.0、v4.8.0、v4.8.1 和 v4.9.0 的登记格式。未在 `--trait-meta` / `--higher` / `--lower` 声明方向的性状，仅保留单性状数值升高描述并标记 `Direction_Declared=No`，从 Top20 亲本名单和跨性状 `Composite_Score` 综合排名中排除。只读输入，所有模块来自当前代码。默认不探测历史版本或自动补算任何阶段。孤立拷出的 `output`、移动后路径不一致的批次及未通过 Stage00 的批次会被拒绝。

可用 `--dry-run` 核对来源、交付表、校正及所需模型文件是否存在。大文件中的位点、分型和注释在正式绘制时检查。预览不写文件，不能代替正式验收。

## 各模块与交付文件

`--plots all` 为默认值，包含以下 18 个模块。也可用逗号列出所需模块。模块共享本批结论，输出中会保留必要的中间表。

| 参数名 | 位置及内容 |
|---|---|
| `phenotype` | `01_Phenotype` 单列与多列表型分布，亚种、ADMIXTURE 分组和统计表 |
| `manhattan` | `02_Single_Trait_Manhattans` 单列分级曼哈顿图。`02_Peak_Tables` 逐区间、逐模型列出实际峰、代表位点及注释 |
| `grid` | `03_Multi_Trait_Grids` 全部所选性状分页面板。超过 12 列时另按一级区间数、二级区间数、最高峰及列名取前 12 |
| `model_compare` | `04_Model_Comparison` 同一性状各已启用单位点模型纵向对齐，使用统一纵轴范围 |
| `locus` | `05_Locus_DeepDive_Packs` 区域关联、LD、基因和外显子、纯合分层、极端材料及工作簿，每性状有 `Loci.tsv` |
| `gene` | `06_FineMapping_and_Genes` 一级和二级区间的后验、可信集、候选基因模型、变异、代表位点、主要单倍型和条件证据，见 `QTL_Index.tsv` |
| `landscape`、`correlation`、`effects` | `07_Shared_Regions` 共享区间分布、表型相关和每对有效人数、共享位点效应方向 |
| `differentiation`、`pyramiding`、`stacking` | `08_Alleles` 籼粳频率和分化、剂量累加、每列前 20 份材料、五折复核、标记组合与可选条件比较 |
| `audit` | `09_Audit` 各级区间的模型支持、稳定性及同一区间候选之间的条件比较 |
| `tables` | `10_Supplement` 统计表、原分级与校正范围、S1–S6 工作簿、双语方法初稿 |
| `supplement` | `10_Supplement/Source_Figures` 本批所选性状的 Stage04 QQ 图和 Stage09 清单内 LD 区块图。保留原 PNG、PDF 和来源清单 |
| `catalog` | `11_Catalog` rMVP MLM 目录命中与 A 类候选曼哈顿图、分面图和每个基因的检索表 |
| `forest` | `12_Marginal_Forest` 指定标记在各所选性状的 rMVP MLM 边际效应、标准误、原始 P 值及正态近似 95% 区间 |
| `panels` | `13_Publication_Panels` 性状分组与相关、局部关联及 LD、基因结构与间距、纯合型与跨性状效应、累加与组合专题页。共用 `03` 中的分面图和 `08` 中的材料表 |

独立的 `Integrated_Evidence.xlsx` 将性状概览、目录命中、未匹配 A/B 类、候选全表和共享区间分成五页。S1 至 S6 分别提供性状质控、目录命中、候选证据、共享位点方向、分化、材料排名。S3 保留入选范围内全部候选，包括无法估计的项。目录未匹配的 A、B 类候选另见 `Catalog_Unmatched_A_B.tsv`。这两类是优先级标签，不能证明基因为新发现。方法初稿需要结合实际试验设计和图表选择复核后使用。

## 参数

命令行优先于[可选 YAML](../config/plots.yaml)。YAML 使用扁平键名，将连字符换成下划线，路径相对于该 YAML。例 `--config config/plots.yaml --formats pdf`。批次路径与输出路径在命令行指定。可用 `python3 gwas.py step --help` 查看入口。

| 参数 | 效果 |
|---|---|
| `--traits` | 默认全部，显式示例 `Height,3-5`。按实际批次的列顺序解析，拒绝重复、越界和未知名称。列名恰为 `ALL` 时可用序号或 YAML 列表单独选择 |
| `--version` | 可选 `no_bpea` 或 `with_bpea`，仅核对已完成批次的模式 |
| `--model`、`--compare-models` | 默认主图 `gemma_lmm`，比较默认使用全部已启用单位点模型。可选 `gemma_lmm,rmvp_mlm,emmax,emmax_cov` 中的已启用项 |
| `--tiers`、`--hide-interchr-ld` | 默认 `1,2,3`，分别为红星、橙菱形、青三角。跨染色体 LD 警告用紫色叉号，允许隐藏 |
| `--y-break` | `auto` 在最高峰达到 18 且高于转折点时压缩上段。转折点取 11 与 Bonferroni 线高度加 3 后上取整的较大者。`off` 保持线性，正数指定转折点。刻度仍为真实 −log₁₀(P) |
| `--label-style`、`--max-labels`、`--no-labels` | `compact` 短标签或 `number` 编号加图下对照，单幅默认上限 10。受图面空间限制，放不下的标记仍保留在峰表 |
| `--tier-label-mins` | 默认 `4,4.8,6,7`，按四种图标顺序。传三个数时警告门槛保留 7。单用 `--label-min-mlogp` 时按基准减 0.5（不低于 0）、基准、基准加 1.2、基准加 2.5 设置 |
| `--forest-snps` | BIM 中的 SNP 标识，逗号分隔。默认取所选一级区间的代表，无一级时取每性状最强的入选二级代表 |
| `--detail-genes` | GFF3 中的 MSU 基因 ID，逗号分隔。仅为专题图选择基因，可以不在正式候选表中。与 `gene` 或 `panels` 同用 |
| `--transcript-view` | 默认 `both`。主图用外显子并集，另附优先 .1 的转录本逐变异图。单独选择 `primary` 或 `union` 可限制视图 |
| `--pin-labels` | 逗号分隔的目录符号或别名、A 类候选 ID 或完整 QTL 标识白名单，忽略大小写，限已选择且有可用峰的区间 |
| `--no-candidate-labels` | 隐藏图上的 A 类候选标注，保留峰表和交付表中的 ID |
| `--no-known-genes`、`--all-known-genes` | 关闭目录注释，或允许显示本性状类别之外的邻近基因 |
| `--formats`、`--dpi`、`--grid-cols` | 默认 `png,pdf`、300 dpi、自动列数。另支持 `svg`、`tif`、`tiff`、`jpg`、`jpeg`。PDF 和 SVG 保留文字对象，密集散点层栅格化 |
| `--auto-top-loci`、`--window-kb` | 每性状默认 1 个，左右各 150 kb。按质控、分级、模型峰强度排序。`--all-loci` 选取所有符合条件的区间 |
| `--locus-anchor` | 自动区间默认按 v2 的 `local` 规则计算局部峰，设为 `model` 可锁定曼哈顿模型峰。手工坐标始终按局部规则处理 |
| `--loci` | 逗号分隔的 `[性状:]Chr号:位置[:半径kb]`，省略性状时应用到所有所选列。允许从 YAML 传入含 `label` 的坐标字典 |
| `--threads` | 本地默认 1，也可用 `--local 4`。Slurm 默认使用分配的核数，不允许超配。每个绘图进程依次处理一个性状的各模型 |

省略 `--traits` 时选择全批。如果存在名为 `ALL` 的性状，`--traits ALL` 只选择这一列。名为 `Chr2` 的性状与简写坐标有歧义时，用 `2:3:120` 表示所有所选列的 2 号染色体位置 3、半径 120 kb，用 `Chr2:Chr3:120` 表示仅该性状的 3 号染色体位置 120。

### 专题图

```bash
# 替换为面板中实际的 SNP 与参考基因 ID。此命令只跑 Stage15。
sbatch --cpus-per-task=4 slurm/stage.sbatch height_01 15 \
    --job-name height_focus --plots forest,panels,catalog,supplement \
    --forest-snps Chr6__2532146 --detail-genes LOC_Os06g05590,LOC_Os06g05690
```

专题图跨性状使用同一标记。位置请求选择窗口内离查询点最近的面板标记。单独点选基因时，未被已有窗口覆盖的基因使用其中点附近最近标记。未检验时保留缺失。目录图红星寻找与目录基因有关的原区间内最小 P，蓝菱形独立检索 A 类基因中点两侧 150 kb。均仅使用 rMVP MLM 的 P ≤ 0.01 位点，无符合条件的位点时在检索表中记录原因。为避免标签重叠，目录峰和 A 类峰分别按 1.8 Mb 与 1.5 Mb 分箱，每类最多展示 8、5 个。峰表保留所有检索。主分级图使用下文的独立规则。

`forest` 按 BIM 的 A1 计量，区间为 β ± 1.96 SE。跨性状效应不汇总。标记方案的条件 OLS、按背景分层的秩和检验与 rMVP MLM 属于不同估计。组合表 `Genotype_Classes.tsv` 仅计入全部指定标记有分型的材料，保留杂合型，不推断单倍相位或重组来源。`Material_Genotypes.tsv` 仍保留每一份原材料。

## 可选表格

同一参考面板可以一次性配置下列资源。表格均为带表头的 UTF-8 TSV，ID 按文本匹配。只有使用独立面板目录 `panel/` 时才自动查找其同级 `annotation/` 中的两个标准文件。显式指定的输入优先。没有提供的分组或注释会在清单中说明。

- `--sample-info` 对应 `annotation/samples.tsv`。`Taxa` 必须唯一且覆盖 FAM，可选 `Subspecies`、`Name`、`Code`。比较每对符合条件的亚群，记录 `Grouping` 和各组有分型的数量。完全缺少亚种时使用 Stage03 的 `Subpop`，原标签保持不变。部分缺失不混填。混合组不参加分化比较。
- `--known-genes` 对应 `annotation/known_genes.tsv`。需含 `MSUID` 或 `Gene_ID`，并提供 `Known_Symbol`、`Known_Traits`、`CHR`、`Start`、`Stop`。基因 ID 唯一，坐标须匹配来源参考。四维模式优先使用明确给出的 `RAPID`，缺失时按可用的 RicePilaf 一对一字典补充。多义映射不自动指派。候选 ID 的匹配见 `10_Supplement/Gene_ID_Mapping.tsv`。用空坐标表示只能按 ID 匹配。也支持带“汇总”页的标准克隆基因 Excel。目录不完整时，未匹配仅说明该版本目录中未收录。
- `--trait-meta` 按 `Trait` 匹配[性状说明](../examples/trait_meta.tsv)，可提供 `Label`、`Category`、`Family`、`Direction`。只允许这五种列名。Trait 要求非空、唯一、无首尾空格。初始化时须覆盖全部所选性状。填写类别时优先使用对应目录注释。无类别时显示附近基因，仅作位置提示。用 `higher` 或 `lower` 明示目标方向，也可用 `--higher Height,Mass`、`--lower Days`。未设方向时按升高计分，只作描述。不要把排名直接解释为育种优劣。
- `--marker-plan` 为 `stacking` 提供[专题方案](../examples/marker_plan.tsv)，示例标识和等位基因仅示范格式。`Group` 为一个比较组，`Traits` 用逗号分列且组内一致。`SNP` 匹配 BIM。`test` 检验 A1 剂量，`Allele` 空白。`adjust` 提供调整位点，填入等位基因时还限定分层展示的纯合背景。`stack` 要填目标等位基因，组合图仅纳入所有指定标记分型完整的材料。显式方案替代按各性状自动选择的组合。专题回归按实际可用的前 5 个主成分和最多 5 个独立祖源列作调整，实际数量写入结果。这些探索性比较不参与 Stage13 候选检验。OLS 采用完整观测和双侧 t 检验，标准误直接从设计矩阵计算。旧专题给标准误设置固定下限，极小量纲下 P 值会受单位影响。新表的 Legacy_SE、Legacy_P 另列该旧规则供复核，主结果使用 SE 和 P。

## 读图时核对

- S1 的 `Fast3_Null`、`Fast3_AI_Rounds`、`Fast3_AI_Change` 报告空模型复算结果。`Fast3_Evidence` 为 `DIAGNOSTIC_ONLY` 时，`Fast3_Withheld_LOD` 只计诊断命中。图上区间和等级来自其余模型。
- 首先核对 S1 和索引中的正式 Fast3 诊断、预估提示、去除模型后受影响区间数、精细定位求解器与边界并列。原始对照详见 `09_Audit/Fast3_Sensitivity.tsv`。v4.4.0 和 v4.5.0 旧批次无重新划区结果时用 NA 表示。
- 本版 Stage10 为绘图建立按染色体索引的全量注释。Stage11 评分仍使用一、二级区间的注释。工作簿中的 `SnpEff_Source`、`SnpEff_Coverage` 与 S3 的 `Scoring_Annotation_Coverage` 分别说明两种范围。旧批次按可用的区间注释标明 FULL、PARTIAL 或 NONE。覆盖不完整时，空表不能排除功能变异。目录命中、性状类别相符与独立验证分列。目录里的额外统计字段不会写回候选记录。


1. `02_Peak_Tables` 的 `Rep_SNP` 来自 Stage08。图标标识对应模型在区间及外扩 10 kb 中最小 P 值的位点。拆分后朝向同一父区间内另一个信号的一侧不扩展。`Rep_P`、`Min_P_SNP` 和图上的模型峰分列显示。新版在启用条件检验时还输出 `10_Supplement/Split_Signal_Conditional.tsv`。标签中的 A 表示本区间有目录未收录的 A 类候选，候选 ID 与峰坐标分别来自基因表和单位点模型，不证明因果。分级综合多种模型的证据，因此一级图标可在某个单模型的阈值线下方。图上 Bonferroni、M_eff 线取自本批面板质控。单图的 λGC 来自对应模型。背景低于 3.5 的散点按网格保留实际点位，其余全部保留。判定峰和检验数量均使用未抽稀的数据。
2. 局部图默认以模型峰为查询中心，在展示区域内优先查找离中心不超过 50 kb 的最小 P 位点。若该范围无有效点则查找展示窗口。用 `Loci.tsv` 区分查询中心、共识代表、模型峰、局部峰和实际 LD 参照。自动区间的两个峰可能不同，局部峰可能落到共识区间外。图中用菱形标出 LD 参照，另一个峰用星形，核查 `Peaks_Differ` 和 `Lead_In_QTL`。LD 为面板内成对有分型的样本上两个位点剂量相关的平方。外显子图使用参考 GFF3，近邻关系不能证明因果。高低极端组各最多 15 份。局部图展示籼、粳和最大合格非 Admixed 亚群，要求两种纯合型各至少 4 人。其他组仍见工作簿。总体表型图的 ADMIXTURE 组检验要求每组至少 3 人。分层检验仅供探索。
3. 精细定位图保留原始 `matched` 或 `wald` 模式。只对收敛窗口显示后验，同一 SNP 在不同窗口的记录分别保留。单倍型面板展示每个候选中人数较多的已分型组及均值标准误。Q+K 对比与 BH 采用交付值，不能用图上的组间差异替代。
4. 表型相关采用成对完整观测。共享区间按所选一级和二级区间合并，间距至多 100 kb，需涉及至少两个性状。共同锚点来自最小 Min_P 的代表位点，rMVP 效应对齐 BIM A1。景观图显示性状类别和共享区间标识。可见区间超过 14 个时，只标注涉及至少 4 个性状的前 14 个。相关性、共享区间和效应方向会随所选性状改变，均不能单独证明多效性。
5. 分化按代表位点筛选，每个参与比较的组至少有 20 份有效分型。仅有籼粳两组时保留原列名，其他情况以 Group_A 和 Group_B 标明顺序。累加评分保留相距至少 1 Mb 的代表位点，最多 10 个，要求至少 70% 有分型。`Allele_Scores_All.tsv` 同时保留连续分与取整分，拟合使用连续分，分组均值使用取整分。五折验证中的位点发现使用了全体材料，只复核效应方向和评分关系，不能当作独立群体预测验证。
6. **校正范围固定在来源批次。** 选择部分性状或分级不会重新计算候选 BH。Stage08 研究性状数与 Stage13 计划内候选检验数是两个量。当前绘图一次读取一个批次，计划未齐时显示 `PENDING` 和不可用的 `BH_Planned`。分批研究的最终校正请查看 [combine 的交付表](../README.md#4-stage13-分批校正)。不将其他研究或未指定的合并表自动写入图中。

## 一次性绘图环境

建议使用独立 Python 3.10 或更新版本，安装[绘图依赖](../env/plots.txt)。在其他站点，示例使用当前 Python 环境执行 `python3 -m pip install -r env/plots.txt`。若标签包含中文，应安装系统可识别的 Noto Sans CJK SC 等字体。Slurm 模板在崖州湾优先使用独立参考目录下的 `plot-env/bin/python3`。在其他站点应确认模板中的解释器与包路径。无需旧绘图项目、旧脚本、固定性状表或指定 PLINK 可执行文件来画图。LD 直接读取当前面板的 BED、BIM 和 FAM。
