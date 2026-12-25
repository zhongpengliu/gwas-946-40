# Stage08 局部信号和代表位点

v4.8.0 保留 v4.7.0 的区间、代表位点、分级和[跨染色体 LD 补充检查](release-4.7.0.md)。[BLINK 和 MLMM](release-4.8.0.md) 使用同一高密度面板，分别计入多位点支持。Fast3 默认关闭。模型共享样本，模型间一致性只能帮助排序。

## 查看单个性状

从该性状的 `Stage08_Consensus/Master_QTL_Consensus.tsv` 开始。按染色体和 `Parent_Start`、`Parent_End` 查找同一原始物理区间。按 `Signal_Index` 排序，用 `Start`、`End`、`Rep_SNP`、`Evidence_Tier` 解读每一行。不要仅凭四舍五入的 QTL 名跨版本关联。退回旧结果核对时也要匹配性状名和研究范围。

### 何时拆分

1. 保留原始种子筛选、区间扩展、BPEA 和物理合并。默认每侧扩展 100,000 bp，允许合并的间距为 200,000 bp。未通过质控的标记不参与建区。
2. 仅考虑相邻种子相距大于 `seed_pad_bp` 的位置。检查横跨该边界的每一对不同种子，按有共同分型的样本计算剂量相关平方。在全体和该性状有观测值的材料中，所有跨界对都必须有可计算的 r²，且均小于 `samechr_high_ld_r2`，默认 0.30。两端高连锁会阻止在中间切开，即使中间标记与两端分别低连锁。
3. 指定区间保持整体，不截断跨界的 BPEA 区间。拆分后每侧最多保留原来的种子延伸长度。如两侧重叠，在中点分开，左右区间不重叠。中间无种子覆盖的空隙不划给任何一侧。
4. `SPLIT_LOW_LD` 表示拆开报告。两个 `Max_Split_r2` 列记录父区间所有实际拆分边界上最大的全体和有表型材料 r²。`SINGLE` 表示未达到间距要求或只有一个种子。`KEEP_LINKED`、`REVIEW_LD_DISAGREEMENT`、`REVIEW_MISSING_LD` 和 `REVIEW_BPEA` 分别表示保留时观察到连锁、判断不一致、信息不足或受保护区间。`FIXED_OVERRIDE` 保留用户指定范围，`QC_REJECTED` 仅供溯源。

这些门槛是保守的报告规则。距离近、标记密集或长距离连锁都可能使多个信号仍被合并。弱连锁不能证明两个变异各自具有因果作用。

### 代表和分级

- 每个模型在局部区间内只提名一个主峰，先按最小有效 P 排序，再按统计量降序、坐标、位点名和模型名确定顺序。无有效 P 的 LOD 命中保留统计量。
- 对每个被提名位点，计算提名同一位点或与之直接连锁的模型数。使用全质控面板及 `tier1_min_lead_r2`，默认 0.60。选支持数最多者。并列时依次看同一位点的提名数、是否为配置主模型、前述稳定排序。指定的代表优先。不会先尝试哪个位点能得到更高等级。
- `Rep_Nominations` 只列恰好提名该位点的模型。`Model_Lead_r2` 给出正式直接连锁核查。不同位点的 PLINK 结果缺失时不计入直接支持。分级公式在每个局部区间独立应用：通过 QC 后，满足 `(N_CampA_Bonf >= 1 或 N_CampA_Peff >= 2) 且 (N_CampB >= 1 或 N_CampA_Bonf >= 3)` 为区域 Tier 1（`P_Bonf = 0.05 / M`，`P_eff = 0.05 / M_eff`），再按与代表位点直接 $r^2 \ge 0.60$ 复核上述条件得到正式 Tier 1，未达直接连锁要求则降为 Tier 2。`Regional_Tier` 是当前局部区间在核对直接支持前的等级。同染色体长距离高 LD 区间通过 `SameChr_LD_Cluster` 与 `SameChr_LD_Cluster_Size` 标记连通分量，用于论文去重计数。REMMAX 严格互作列 `REMMAX_Epi_Hit` 仅采信全集 Bonferroni 显著对，BH 显著对单独列于探索列 `REMMAX_BH_Exploratory`。
- `Parent_Rep_SNP` 用于核对原物理范围的最小 P 代表或指定代表。相同 P 和统计量按稳定顺序处理。`Min_P`、`Min_P_SNP`、`Min_P_Model` 是局部区间最小有效 P 及其来源。`Rep_P`、`Rep_P_Model` 只取代表自身的有效 P，没有则为 NA。各数值仍保留原模型口径，不能将多位点模型初筛 P 当成 GEMMA 的 P。

## 条件分析与后续表格

单独执行 Stage09。开启 `conditional_lmm` 且父区间中至少有一个子区间达到配置的条件分析等级时，在 `Stage09_FineMapping_Audit/conditional/split_signal_conditional.tsv` 查看所有兄弟信号的有向配对。控制 `Condition_SNP`，比较同一个 `Target_SNP` 的 GEMMA 原始 P 与条件 P。仅比较扫描范围内可估计的标记。不可估计或缺基线不能作为阴性证据。三级代表可在此作为条件协变量，但不会因此获得正式精细定位窗口。两个三级信号单独组成的区间默认不计算。条件结果不用于自动升级、降级或证明独立性。

Stage12 交付各局部区间。Stage13 按实际候选重新校正。Stage15 将双向复核汇总到 `10_Supplement/Split_Signal_Conditional.tsv`。主图取每个模型的峰，向外延伸 10 kb 时避开内侧拆分边界。旧批次仅按其原有字段展示，不推断未计算的分区和检验。
