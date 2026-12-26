# 水稻定量性状全基因组关联分析通用流程 · v4.9.0

**[本版改动与验收方法](docs/release-4.9.0.md)**　在 [v4.8.1](docs/release-4.8.1.md) / [v4.8.0](docs/release-4.8.0.md)（高密度剪枝面板 BLINK Kansas + MLMM、全密度 rMVP FarmCPU、稀疏面板 BLUPmrMLM、Fast3 默认关闭）基础上，修复 Stage11 跨窗口证据归属、严格化 REMMAX 互作口径并新增 Hub 膨胀诊断、增加同染色体高 LD 自动分簇与 Stage15 未声明方向保护，同时支持 `--site` / `GWAS_SITE` 通用站点解耦、`--trait-meta` 初始化冻结及 `--resume` 断点续跑。

**[Stage08 局部信号与代表位点](docs/stage08-signals.md)**　保留物理合并区间。跨界的种子位点在全体与有表型材料中都呈低连锁时，分开选代表并独立分级。Stage09 提供双向条件复核。请使用新批次，保留已有分析。

完成一次站点配置（`--site site.yaml` 或 `export GWAS_SITE=/path/to/site.yaml`）后，复用同一套质控基因型面板时，**只需替换表型 TSV 文件并指定新的批次名即可直接运行**。每次只执行指定阶段，完成后停止。

**[Stage15 绘图与汇总](docs/stage15.md)** 读取已完成批次，按实际性状生成分级曼哈顿图、模型比较、局部 LD、基因与单倍型图、共享区间、材料分析及补充表。可单独读取原地保存的 v4.4.0、v4.5.0、v4.6.0、v4.6.0-rc.2、v4.7.0、v4.8.0 和 v4.8.1 批次。旧批次没有记录的诊断不作推断。已有的 Stage13 继续负责候选检验校正。

默认按性状和模型并行。MAGMA 每个性状最多同时运行 12 个染色体进程，汇总后在全基因组范围内校正一次。切换串行模式和查看并行范围见下文及[分阶段说明](docs/release-4.6.0.md#分阶段并行策略)。

**仅启用 Fast3 时执行下述检查。** 保留更新前的方差分量，核对 AI-REML 收敛后使用有测值材料中可估计的标记汇总方差比。发生 HE 回退时保留扫描，命中仅供诊断。Stage08 另算一份去除 Fast3 后的区间对照，Stage12 与 Stage15 分开显示预估提示和正式校准诊断。

**精细定位默认使用配套计算和一维方差求解。** Stage09 按同一 GEMMA 零模型调整表型与分型，在相同样本上计算输入统计量和 LD。默认要求每个效应的概率、边际 PIP 和缩放后的方差分量连续三轮变化均小于 10⁻⁷。它会影响可信集、基因排序和后续候选校正。新批次不要沿用其他输入方式生成的候选名单或校正值。

## 1. 填写表型表

使用 UTF-8 编码的 TSV。首行是列名，第一列用文本保存材料 ID，保留前导零，不能使用字面值 `NA` 或带空白的 ID。每份材料一行，顺序任意。其余列是整理好的定量性状。[示例文件](examples/traits.tsv)中的 ID 为虚构示例。

- 面板内材料都要有行，未测的格子写 `NA`。面板外材料只计入排除统计。若需分析面板外材料，先复核基因型和样本质控，另建面板。
- 性状名最多 100 个字符，用英文字母开头，其余只用英文字母、数字、下划线，例如 `Height_2026` 和 `GrainWidth_BLUP`。列名不可重复，避开首列名及 `Taxa`、`NA`、`NaN`、`Inf`、`Infinity`、`TRUE`、`FALSE`、`NULL`，这些名称不区分大小写。
- 避免以同一字符或片段连续重复 20 次或更多次结尾，Snakemake 会拒绝这种通配符。初始化时会明确提示更名。
- R 会改写 `if`、`else`、`repeat`、`while`、`function`、`for`、`in`、`next`、`break`、`NA_integer_`、`NA_real_`、`NA_complex_`、`NA_character_` 这些列名。请换成有实际含义的名称，例如用 `NextYear` 代替 `next`。
- 每个性状在质控后的面板内至少需要 50 份有效观测，且数值有变异。这是必需模型 MAGMA v1.10 的 `--pval N=` 下限。面板外观测不能补足人数。统计功效还取决于样本量、等位基因频率、群体结构和缺失模式。
- 负数默认作为测值。使用数字标记缺测时需明确指定代码。若不同列采用不同编码，请先整理为 `NA`。

## 2. 创建批次

在服务器的新版仓库根目录执行。新站点先阅读[Linux 环境和资源准备](docs/portable-linux.md)。批次目录、工具位置和表型列名一经初始化就固定，换数据请另取批次名。

可选的原表复核只读数值型 TSV，输出到一个新目录。对比不同年份或地点时要把这些列一并提供。只交一列无法比较未提供的列。

```bash
python3 gwas.py audit ~/data/raw.tsv raw_review --traits Height_SiteA Height_SiteB
```

```bash
# 首次或任意集群：先设置站点配置（或通过 --site 传入）
export GWAS_SITE=/path/to/site.yaml
/path/to/python3 gwas.py init height_01 /path/to/height.tsv --site "$GWAS_SITE"
```

批次名和研究名最多 100 个字符，使用英文字母、数字和下划线，非首位还可用 `.` 和 `-`。检查 `panel_samples`、每列的 `n_valid` 和 `excluded_observed`，确认性状、启用模型及研究范围。程序把所选列和生效参数分别写入 `runs/height_01/input/traits.tsv` 和 `runs/height_01/config/config.yaml`。请保留这两个文件原样。更换表型时使用新的批次名。

| 可选需求 | 初始化参数 |
|---|---|
| 有分组、地点等其他列 | `--traits Height GrainWeight` 只选择待分析列 |
| 数字缺测码 | `--missing-code -99` 对所有选中列生效，可重复指定 |
| 提供外部遗传力 H² | `--heritability h2.csv`，按 [output_col,H2](examples/h2.csv) 匹配，H² 在 0 到 1 之间或为 NA。可选 source_type 支持 BLUP、zBLUP、SingleEnv、External |
| Stage08 的研究范围 | `--study-size 9` 指定 Bonferroni 的性状数。默认用计划名单长度，未给名单时用本批性状数 |
| 同一候选研究分批分析 | 每一批初始化时传入相同的 `--study-plan plan.tsv`。见下文的 Stage13 操作 |
| 启用 BPEA 或明确关闭 | `--bpea` 或 `--no-bpea`，省略时采用站点设置 |
| MAGMA 串行对照 | `--magma-mode serial`，仅影响 Stage07。默认 `chromosome` |
| GEMMA 串行对照 | `--gemma-mode serial`，仅改变 Stage04 的扫描方式。默认 `chromosome` |
| Fast3 对照 | `--fast3-qtn` 在本版多位点组合上额外启用 Fast3，默认 `full`。原生历史对照需同时使用 `--fast3-qtn --fast3-calibration original`。若需复现旧结果请使用对应旧版与原配置 |
| 方差求解对照 | `--finemap-solver original` 用原 SuSiE-inf 方差求解。默认 `profile`。选择矩估计时使用 `original` |
| 精细定位方法对照 | 默认 `--finemap-mode matched`。单独建批时可用 `--finemap-mode wald` 复核逐位点 Wald 统计量与原始分型 LD 的组合 |
| 冻结性状方向与标签 | `--trait-meta trait_meta.tsv`，声明 `Direction`（`higher`/`lower`）供 Stage15 优异排名与综合评分使用 |
| 自定义站点或面板 | `--site /path/to/site.yaml`（或环境变量 `GWAS_SITE`）与 `--panel /path/to/panel` |
| 从新基因型建面板 | 同时指定 `--vcf /path/to/raw.vcf.gz --keep-samples /path/to/keep.txt`，跳过默认面板，执行 00 至 15 |

例如，下面这条命令新建一个带性状方向表、将 MAGMA 切换为串行的批次，需另行逐阶段提交。

```bash
/path/to/python3 gwas.py init height_serial /path/to/height.tsv --site "$GWAS_SITE" --trait-meta examples/trait_meta.tsv --magma-mode serial
```

## 3. 单独提交每个阶段

**复用固定面板按 00 → 02 → 04 至 15 的顺序操作，跳过 01 和 03。** 从仓库根目录运行。以下每个命令对应一个独立操作。等前一个主控作业在 Slurm 显示 `COMPLETED` 且退出码为 `0:0`，再执行下一条。

```bash
# 环境与工具探针检查（集群模式同时核验 sbatch 可用，不提交计算子作业）。查看 slurm-作业号.out 末尾的 PASS 或 FAIL。
sbatch --cpus-per-task=8 slurm/stage.sbatch height_01 00
```

```bash
# 复用面板，完成后查看 output/Stage02_Phenotype/phenotype_audit.json 中的样本数、缺失和 H²。
sbatch slurm/stage.sbatch height_01 02
```

```bash
# 只预览 Stage04，不提交计算（支持在已有部分输出时做只读检查）。
/path/to/python3 gwas.py step height_01 04 --dry-run
```

```bash
# 正式运行 Stage04。多性状长阶段（02/04/05/06）建议显式提高主控时限，避免 12 小时默认上限中断控制器。
sbatch --time=2-00:00:00 slurm/stage.sbatch height_01 04

# 若某阶段中途因单性状 OOM/超时中断，排查后可加 --resume 续跑未完成子作业（触发 Snakemake --rerun-incomplete）：
sbatch --time=2-00:00:00 slurm/stage.sbatch height_01 04 --resume
```

`slurm/stage.sbatch` 会自动优先使用环境变量 `GWAS_PYTHON` 或当前批次冻结的 `runtime.host_python`（要求 Python ≥ 3.10），不再受计算节点默认旧版 `/usr/bin/python3` 影响。查询作业状态使用 `sacct -X -j 作业号 -o JobID,State,ExitCode,Elapsed`。失败后先检查主控日志，再看本批 `log/stage编号/` 及 `log/slurm-*`。默认不加 `--resume` 时，已有阶段输出受保护防止误覆盖；不要手动删除锁文件。

主控默认 2 核、12 小时，使用站点默认分区。00 直接在主控内做独立的工具检查，上例给它 8 核。01–14 单独为计算子作业分配 CPU。15 直接使用主控分配到的核数。长作业建议显式指定时限，例如 `sbatch --time=2-00:00:00 slurm/stage.sbatch height_01 04` 或 `--time=4-00:00:00`（Stage06）。主控和子作业都省略 Slurm 内存参数。调整子作业线程上限、分区和账号见[调度说明](profiles/cluster_generic/README.md)。

| 阶段 | 完成后查看 | 需要 |
|---|---|---|
| 00 | 工具实测、配置与输入检查 | 初始化 |
| 01 | 样本筛选、分染色体提取、变异质控、全量与稀疏面板 | 新建面板时执行 |
| 02 | `Stage02_Phenotype/traits.clean.tsv` 和表型审计 | 01 或外部面板 |
| 03 | 亲缘矩阵、PC、亚群、LD 衰减与局部 LD 图 | 01，复用面板时跳过 |
| 04 | 单位点 GWAS、λ、QQ 图和曼哈顿图 | 01–03 |
| 05 | 多位点模型、复用面板时生成本批高密度子集，核对 BLINK Kansas 和 MLMM extBIC | 04 |
| 06 | REMMAX 和可选 BPEA | 04 |
| 07 | MAGMA 基因水平统计 | 04 |
| 08 | 各性状共识区间、分级、QC 和 `Fast3_Sensitivity.tsv` | 04–06 |
| 09 | 精细定位、可选条件模型与缺失敏感性 | 08 |
| 10 | SnpEff 一、二级区间和分染色体注释、RicePilaf | 08 |
| 11 | 候选、单倍型、同样本比较 | 07–10 |
| 12 | 按性状的报告、图和 `AllTraits_*.tsv` | 00–11 |
| 13 | `Stage13_Candidates/Candidates.tsv`、`Trait_Coverage.tsv` | 08、11 |
| 14 | `AllTraits_Tier_Robustness.*.tsv` 和 `AllTraits_Model_Sensitivity.*.tsv` | 04、08、12 |
| 15 | [绘图与汇总](docs/stage15.md)，先看 `figures/批次名/00_Index.html` | 完成 00–14，面板可以复用 |

01–14 的输出相对于 `runs/批次名/output/`。05–07 在 `traits/性状/` 下，08–12 再分为 `no_bpea` 或 `with_bpea`。阶段之间不会自动补跑。默认不加 `--resume` 时已有阶段目录均受保护；中途失败可用 `--resume` 续跑未完成目标，更换参数或数据请另建批次。

```bash
# Stage14 完成后单独绘图。只重画时加 --job-name height_01_fig2。
sbatch --cpus-per-task=4 slurm/stage.sbatch height_01 15
```

Stage15 在该作业内按性状并行，默认输出 300 dpi PNG 和带可编辑文字的 PDF。每性状默认生成一个局部 LD 包，一级、二级区间均生成精细定位图。加 `--all-loci` 可为各级全部有可用位点的区间生成局部包。没有区间时保留可评估的图和空表。换表型无需改绘图脚本，指定育种方向、类别标签或专题比较时见[可选表格](docs/stage15.md#可选表格)。

## 4. Stage13 分批校正

**常规单批分析无须名单或合并。** 同一次研究若拆成几批，开始前按[示例](examples/study_plan.tsv)准备 UTF-8 制表符分隔的 `Study` 和 `Trait` 两列。只列一个研究名，每个计划性状恰好一行。所有批次使用同一顺序的名单、同一面板和分析设置。每批的输入表可以不同。

以下示例把同一表的两列分别建批。每个批次仍按第 3 节单独运行各阶段。两条初始化命令不会提交计算。

```bash
/path/to/python3 gwas.py init growth_a /path/to/traits.tsv --site "$GWAS_SITE" --traits Height --study-plan examples/study_plan.tsv
/path/to/python3 gwas.py init growth_b /path/to/traits.tsv --site "$GWAS_SITE" --traits GrainWeight --study-plan examples/study_plan.tsv
```

每批 Stage13 均完成后，从本版仓库根目录执行一次合并。若要并发读取，可在已分配相应 CPU 的计算节点加 `--workers 4`。

```bash
/path/to/python3 gwas.py combine Growth growth_a growth_b
```

查看 `studies/Growth/Stage13_Candidates/Trait_Coverage.tsv`，按名单核实批次、性状、候选与可检验数。无候选的性状也必须到齐。随后读取同目录的 `Candidates.tsv`。合并使用 Stage11 的原始 P 值，按名单顺序合并后统一校正。程序对照各批 Stage00、配置、Stage08、Stage11 与 Stage13 表。漏批、重复性状、设置不匹配、既有输出都会中止。

| 结果列 | 解释 |
|---|---|
| `QK_FDR_Trait` | Stage11 对本性状可估计的对比校正，含符合条件的额外锚点 |
| `BH_Batch`、`M_Batch` | 本批入选候选的 BH 值和检验数，合并后仍保留来源批次的数值 |
| `BH_Planned`、`M_Planned` | 仅在 `Correction_Scope=COMPLETE` 时填写，按完整名单的候选统一校正。没有名单且未拆批时与本批相同 |
| `PENDING` | 已给名单，仍有性状尚未纳入。本批只有 `BH_Batch` |
| `BATCH_ONLY` | 只给了大于本批性状数的 `--study-size`，未给名单。无法推断完整候选范围 |

例如 Stage08 预设 9 个性状，Stage13 只预设其中 4 个性状作候选复核。每批都指定 `--study-size 9` 和同一张四性状名单。得到的 `BH_Planned` 仅覆盖这 4 个性状。若希望覆盖 9 个性状，应在初始化前列齐 9 个性状，等所有批次完成后再合并。

## 如何读候选结果

- 先看 Stage12 的 `SuSiE_Input`、`SuSiE_Converged`、`SuSiE_Windows` 和 `SuSiE_Notes`。有提示时看对应的性状报告及 Stage09 的 `susie_summary.json`。PIP 已收敛的窗口仍可能有方差更新警告。没有可信集不等于没有遗传效应。
- Stage09 位点表保留单点模型的 `BETA`、`SE` 和 `z`。实际输入见 `z_input` 和 `SuSiE_Input`。正式候选计算使用六位有效数字的 `PIP`，另有 `PIP_Full` 便于复算。`cs_id` 可含多个可信集，边界并列见 `susie_summary.json` 的 `boundary_ties`。[方法和诊断](docs/release-4.6.0.md#精细定位输入与对照)说明两种模式、异常处理及适用范围。Stage13 的候选表、覆盖表均标明方法，跨批汇总只接受相同分析设置。
- Stage12 报告列出候选末位与紧随其后的同分基因。个别窗口的 PIP 对数值精度敏感，若两者主要靠很小的 PIP 差异分出先后，实验前请复核 Stage11 全部基因表和其他独立证据。

- **Stage08 分级公式与阈值口径**：单性状严格阈值 $P_{\text{Bonf}} = 0.05 / M$，LD 剪枝有效标记参考阈值 $P_{\text{eff}} = 0.05 / M_{\text{eff}}$（$M_{\text{eff}}$ 为 Stage01 独立 LD 剪枝后剩余标记数）。通过位点 QC 后，Tier 1 要求满足 `(N_Linked_CampA_Bonf >= 1 或 N_Linked_CampA_Peff >= 2) 且 (N_Linked_CampB >= 1 或 N_Linked_CampA_Bonf >= 3)`，其中所有支持模型主峰须与代表位点直接 $r^2 \ge 0.60$。Tier 1 属于多模型优先级分层，不等同于跨性状研究范围 Bonferroni 显著（请同时核查 `Pass_StudyWide_Bonf`）；同染色体长距离高 LD 区间请按 `SameChr_LD_Cluster` 合并计数。
- Stage08 的 `Model_Lead_r2` 仍来自全质控面板。`Model_Lead_r2_Pheno` 和 `Model_Lead_N_Pheno` 分别给出该性状有测值且两个位点均有分型时的剂量相关平方和人数。`Lead_LD_Sensitivity` 的 CROSSED 表示跨过分级阈值，NA 表示无法比较，二者都需要复核。
- Stage05 的 `blink_audit.json` 记录 Kansas 来源。没有显著位点时仍保存扫描表。BLUPmrMLM 的 `intermediate.csv` 用 `Status` 区分正常、单态、异常方差与异常效应。不可估计的 P 值为 NA，不参加筛选。
- Stage10 的 `ricepilaf_boundary_ties.tsv` 列出评分截断处全部同分基因。总分相同时按基因 ID 升序，固定取前 N。该次序没有生物学优先含义。
- Stage12 即使没有入选区间也报告单位点模型 QC。检查 `Single_Locus_Warnings`、每个模型的有效和无效行数、λGC。保留警告模型，结合 Stage14 复核。
- 先看 Stage12 的 `AllTraits_Pipeline_Summary.*.tsv` 中的 `BLUPmrMLM_Fit`、`REMMAX_Fit`、`REMMAX_Hub_Warn` 和 `Fast3_Notes`。方差分量未收敛（NOT_CONVERGED）或无法核实（UNVERIFIED）时，BLUPmrMLM 位点和 REMMAX 互作只供诊断，不计入共识证据。`REMMAX_Epi_Hit` 仅采用全集 Bonferroni 显著（`SIG_BONF=Yes`）；`REMMAX_BH_Exploratory` 受强主效位点与位点共享非独立性影响，仅作探索性参考（出现 `REMMAX_Hub_Warn=Yes` 时切勿按严格互作解读）。
- Stage11 基因表新增 `Covering_Windows`、`Evidence_Window` 和 `SuSiE_Window_Status`，明确区分所有覆盖窗口与实际贡献 `Max_PIP`/`In_CS` 的单一收敛窗口。
- Stage12 汇总和 Stage15 表 S1 的 `HD_SNPs`、`HD_Bonferroni` 报告实际剪枝标记数和阈值。`HD_N_Invariant` 列出在该性状实测材料中分型不足两类的标记数，`HD_N_Tested` 列出实际送入拟合的数量。多重检验分母保持为剪枝后标记总数。分别核对 `BLINK_N_Sig`、`MLMM_N_Selected`、`MLMM_N_Passing_P` 和 `MLMM_N_Sig`。最后一项只取后两类标记的交集。若 `MLMM_Max_Forward < 9`，通常说明 GAPIT `mlmm_cof` 在残余伪遗传力 `< 0.01` 时按防过拟合规则提前终止前向搜索；若 `MLMM_Optimum_At_Limit` 为真，应检查搜索上限对解释的影响。

### 可选 Fast3 对照

默认关闭时，Fast3 的移除对照不提供额外证据。以下各项仅供启用 Fast3 的批次核对。

- Stage05 为 Fast3 QTN 准备表型时减去实测均值并保留缺失位置。均值见本批 `log/stage05/s05_fast3_qtn_性状名.log`。若样本方差不超过 0.1，Fast3VmrMLM 3.0 会自行做秩逆正态变换，审计和报告标记 `RANK_INT`。该模型的效应请按变换后的尺度解释。
- Fast3 默认用原生串行内核分块并行初筛，在全基因组范围一次选点。原生初筛的缺失率上限为 15%。用 Stage12 汇总或 Stage15 表 S1 的 `Fast3_Screen_Total`、`Fast3_Screen_Tested`、`Fast3_Screen_Filtered` 核对扫描总数、有效数和过滤数。原始 CSV 保留过滤行，绘图只用有效 P 值。`--fast3-calibration original` 用于复查历史结果，保留了软件原有的并行扫描差异。
- 在 `Fast3_Null`、`Fast3_AI_Rounds` 和 `Fast3_AI_Change` 核对空模型。`AI_CHECKED` 表示单独保存前一轮数值后，按原准则完成收敛检查。原生更新可同时改变旧值，导致过早停止。每次更新明细见 Fast3 原始结果子目录里的 `null_fit.tsv`。`HE_NATIVE` 和 `HE_AFTER_AI` 均只供诊断。`NATIVE_CONTROL` 只用于另建批次对照，可能受原生提前停止影响。
- `HE_FALLBACK` 表示 Fast3 的空模型改用了 HE 回归。软件用独立的 `HEseed` 抽取 1,000 对材料估计方差分量。更换材料对仍可能改变结果。这种情况下，本性状 Fast3 的 LOD 命中仅供诊断，由其余模型决定正式共识。全量校准和原抽样对照都执行这条规则。单独出现 `RANK_INT` 不会排除命中。
- 在 Stage12 汇总或 Stage15 表 S1 查看 `Fast3_Evidence`。当值为 `DIAGNOSTIC_ONLY` 时，送入 Stage08 的命中数 `Fast3_N_Sig` 为 0。保留的命中数见 `Fast3_Withheld_LOD`，位点、LOD 和原因保存在各表型 `Stage05_MultiLocus_GWAS/fast3_qtn/fast3_qtn.withheld.tsv`。原始工作簿和全扫描仍保留。此时去掉 Fast3 的对照使用相同输入，结果一致不能证明模型稳定。
- 核对 `calibration.tsv`、`chromosome_sums.tsv` 与 Fast3 审计表。`full` 在空模型阶段也会打印软件自带抽样的上限提示，该次抽样的方差比不参与扫描。若正式拟合有提示，需另行判断。变异系数非有限或最终方差比的有限分量绝对值达到 10¹² 时也会提示。`NO_QTN` 只在软件明确报告无命中且完整扫描通过核验后出现。若软件代入 50% 遗传力（H2_DEFAULTED）或最终方差比非有限（GAMMA_NONFINITE），该次命中只供诊断。Fast3 与 BLUPmrMLM 被留作诊断的 LOD 命中数见各自审计文件的 `n_withheld_lod`。
- 用打乱的表型作对照时，Fast3 也可能检出多个达到阈值的标记。优先检查移除该模型后区间能否保留。Stage08 用同一套规则去除 Fast3 后重新划区，查看 `Fast3_Sensitivity.tsv` 中消失、拆分、代表位点及等级变化。Stage14 在固定的一级区间上做逐模型复核。若需改变正式入选范围，用独立站点配置关闭该模型后另建批次重跑。
- Stage11 的 `MONOMORPHIC_OTHER` 表示共同样本中对照只剩一组。相应条件检验 P 为 NA，只能解读不含该对照的基线。
- Stage12 图 2 和图 3 按区间和基因分别展示。条目较多时，PNG 预览第一页，PDF 包含所有页。图 3 的点为各组实测均值，括号里是人数。比较调整群体结构和亲缘关系后的关联请查 `Top_Gene_Haplotype_Contrasts.tsv`。
- Stage13 的 `N_High_Mod` 为功能变异数，`N_Func_P` 为有有效 P 值的变异数。`Func_Var_Status` 区分 NO_VARIANTS、NO_VALID_P、PARTIAL 和 OK。只有确实观察到的 P 值才参与取最小值。
- `Top_Candidate_Genes_Per_QTL.tsv` 按既有多维证据排序。默认每个入选 QTL 最多取 3 个非 TE 基因。`Top_Gene_Haplotype_Contrasts.tsv` 检验每个入选基因，性状内 BH 仅使用可检验的 P 值。失败原因保留在状态列。
- `Candidate_Pairs.tsv` 比较同一区间内的候选。共同样本必须通过两边的分组要求，少于阈值的组反复剔除直至稳定。`shared` 和 `given_other` 分别对应同样本基线和控制另一基因。完整检验遇到共线性保留 `PARTIAL_ALIAS`。`extra_given_other` 只检验剩余可估计维度。检查样本数和自由度后再解释。
- `given_peak` 使用 Stage08 的 **Rep_SNP**，它可能不同于单个模型的主峰或最高 PIP 位点。对照列为 `shared_peak_called`，仅纳入主峰有分型的共同样本。重复坐标、单态及缺失标记明确标记。条件分析为探索性检验，未纳入候选主检验 BH。
- Stage13 的 BH 分母为相应范围内全部入选的性状、区间及基因组合，不可估计项计入分母并保留 NA，额外锚点不计。`Coverage` 为可用分组人数占该性状有效样本的比例。候选从同一批 GWAS 中筛出，排名、单倍型关联和变异 PIP 不能证明因果。

## 适用范围

完整候选评分需要 GEMMA、rMVP MLM、MAGMA、SuSiE、SnpEff 和 RicePilaf。关闭这些必需模块会在初始化时报错，避免不同批次的四维评分含义改变。EMMAX 两种模式需要成对开关。LD 图和条件分析可分别关闭，关闭后不调度相应作业。MAGMA 和 SuSiE 默认均使用 GEMMA 的标记。MAGMA 可单独指定 `magma.source_model`。精细定位 `matched` 要求 `finemapping.susie_source_model` 为 `gemma_lmm`。若要比较其他来源须显式选择 `wald` 和已启用且提供标准误的单位点模型。条件模型基线固定来自 GEMMA。

当前支持同一水稻参考体系下的定量性状宽表，包括外部已估计的 BLUP。重复测量长表需要预先整理。二分类专用模型、自动拟合 BLUP、自动 QEI 和跨物种分析不在本入口内。迁移到其他站点时用 `--site` 指定配置副本，并核对 Slurm 分区、账号、软件路径和参考数据。仓库和计算目录路径请避免空格与 shell 特殊字符。

[站点准备](docs/portable-linux.md)和[版本说明](docs/release-4.8.1.md)介绍面板要求、软件与测试方法。新批次只使用本版目录。
