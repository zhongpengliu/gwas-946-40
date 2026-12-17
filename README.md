# 水稻定量性状 GWAS · v4.0.0

为崖州湾现有水稻面板设计。新表型只需要一个批次名和一张 TSV 表，可以复用基因型质控、亲缘矩阵、PC 和亚群结果。每次只提交一个阶段。**新批次从 `gwas.py init` 开始**，分析结果保存在 `runs/批次名/`，不进入 Git。

## 第一次使用

在已安装本项目依赖的崖州湾账号下，从仓库根目录操作。需要 Python、PyYAML、Snakemake 8 和 cluster-generic 插件，以及[站点配置](config/config.yaml)中指定的容器、统计程序和水稻 MSU7 数据库。已实测的 Snakemake 版本为 8.18.2 和 8.30.0。克隆仓库不会安装外部软件和面板数据。

```bash
git clone --branch v4.0.0 https://github.com/zhongpengliu/gwas-946-40.git rice-gwas-v4
cd rice-gwas-v4
```

### 1. 换表型，建批次

[表格样例](examples/traits.tsv)只展示格式。实际分析请填入与基因型一致的样本 ID。第一列为 ID，其后每列为一个已整理的定量性状。首行写列名，文件使用 UTF-8 和制表符，缺失值推荐写 `NA`。保留样本 ID 前导零。不要把分组、地点或品种名当作性状。性状名建议以字母开头，使用英文、数字和下划线。

```bash
# 同一水稻面板换性状。面板路径指向含 Stage01 和 Stage03 的目录。
~/miniconda3/bin/python3 gwas.py init height_01 ~/data/height.tsv --panel ~/population_snp/rice_gwas_panel_v4
```

- 默认读取 ID 以外的全部列。若表中有元数据，用 `--traits Height Weight` 指定列。输入至少要有两个不同的有效数值，统计模型还需要足够的样本量。
- 复用面板时保留所有面板材料的行，未测的值写 `NA`。程序检查文件、样本 ID 和矩阵维度。亲缘矩阵没有行名，必须与 FAM 来自同一批、同一顺序。切勿混用不同来源的矩阵。
- 研究范围默认等于本批选择的性状数。若分批执行已计划的 40 个性状，每次显式加 `--study-size 40`，避免缩小 Stage08 的 Bonferroni 分母。该参数不合并不同批次的候选检验。
- 可选 `--heritability h2.csv`，至少含 `output_col,H2` 两列。未提供时不读取旧项目的 H²。可选 `--bpea` 须在初始化时指定。
- 首次从原始 VCF 建面板时省略 `--panel`。Stage01 根据所选性状是否有观测值筛选样本，跨批次比较时应复用同一个已完成的面板。
- 初始化只将所选列写入本批的 `input/traits.tsv`，并生成独立配置。此后不要原地改表或配置。下一次换数据，使用新批次名即可。程序遇到已有批次或已有阶段输出会停止。

### 2. 分步提交

```bash
# 只检查本批环境。查看 slurm-作业号.out 末尾的 PASS 或 FAIL。
sbatch slurm/stage.sbatch height_01 00
```

每次等上一条**主控作业**在 Slurm 显示 `COMPLETED`、退出码 `0:0` 后再提交下一步。主控尚未退出时可能持有工作目录锁。可以用 `sacct -X -j 作业号 -o JobID,State,ExitCode,Elapsed` 查询。失败时先看主控日志，再看批次的 `log/stage编号/` 和 `log/slurm-*`。不要删除锁或强制覆盖结果。

```bash
# 复用面板时跳过 01 和 03。02 只对齐表型。
sbatch slurm/stage.sbatch height_01 02
```

```bash
# 查看将要执行的任务，不提交计算。缺少上游文件时会报错。
~/miniconda3/bin/python3 gwas.py step height_01 04 --dry-run
```

确认后用 `sbatch slurm/stage.sbatch height_01 04` 执行。其余步骤只换末尾两位数字。默认主控使用 Normal、Low，限时 12 小时。预计较长的阶段可使用 `sbatch --partition=Low --time=4-00:00:00 slurm/stage.sbatch height_01 06`。各子作业按其规则申请资源。

| 阶段 | 完成后查看 | 需要 |
|---|---|---|
| 00 | 工具实测、配置与输入检查 | 初始化 |
| 01 | 样本筛选、分染色体提取、变异质控、全量与稀疏面板 | 新建面板时执行 |
| 02 | `Stage02_Phenotype/traits.clean.tsv` 和表型审计 | 01 或外部面板 |
| 03 | 亲缘矩阵、PC、亚群、LD 衰减与局部 LD 图 | 01，复用面板时跳过 |
| 04 | 单位点 GWAS、λ、QQ 图和曼哈顿图 | 01–03 |
| 05 | 多位点模型和 BLINK Kansas 来源记录 | 04 |
| 06 | REMMAX 和可选 BPEA | 04 |
| 07 | MAGMA 基因水平统计 | 04 |
| 08 | 各性状共识区间、分级和 QC | 04–06 |
| 09 | 精细定位、条件模型与缺失敏感性 | 08 |
| 10 | SnpEff、RicePilaf | 08 |
| 11 | 候选、单倍型、同样本比较 | 07–10 |
| 12 | 按性状的报告、图和 `AllTraits_*.tsv` | 00–11 |
| 13 | `Stage13_Candidates/Candidates.tsv` | 08、11 |
| 14 | `AllTraits_Tier_Robustness.*.tsv` | 04、12 |

所有输出相对于 `runs/批次名/output/`。05–07 在 `traits/性状/` 下，08–12 再分为 `no_bpea` 或 `with_bpea`。阶段之间不会自动补跑。多个性状可在同一阶段调度并行作业。已有阶段目录包括失败后留下的部分结果均受保护，重新分析请另建批次。复用面板可省去重复的 01 和 03。

## 如何读候选结果

- `Top_Candidate_Genes_Per_QTL.tsv` 按既有多维证据排序。默认每个入选 QTL 最多取 3 个非 TE 基因。`Top_Gene_Haplotype_Contrasts.tsv` 检验每个入选基因，性状内 BH 仅使用可检验的 P 值。失败原因保留在状态列。
- `Candidate_Pairs.tsv` 比较同一区间内的候选。共同样本必须通过两边的分组要求，少于阈值的组反复剔除直至稳定。`shared` 和 `given_other` 分别对应同样本基线和控制另一基因。完整检验遇到共线性保留 `PARTIAL_ALIAS`。`extra_given_other` 只检验剩余可估计维度。检查样本数和自由度后再解释。
- `given_peak` 使用 Stage08 的 **Rep_SNP**，它可能不同于单个模型的主峰或最高 PIP 位点。对照列为 `shared_peak_called`，仅纳入主峰有分型的共同样本。重复坐标、单态及缺失标记明确标记。条件分析为探索性检验，未纳入候选主检验 BH。
- Stage13 的 `BH_Planned` 以本批全部入选的性状、区间及基因组合为分母，不可估计项保留 NA，不计额外锚点。`Coverage` 为可用分组人数占该性状有效样本的比例。候选从同一批 GWAS 中筛出，排名、单倍型关联和变异 PIP 不能证明因果。

## 适用范围

当前支持同一水稻参考体系下的定量性状宽表，包括外部已估计的 BLUP。重复测量长表需要预先整理。二分类专用模型、自动拟合 BLUP、自动 QEI 和跨物种分析不在本入口内。迁移到其他站点时用 `--site` 指定配置副本，并核对 Slurm 分区、账号、软件路径和参考数据。仓库和计算目录路径请避免空格与 shell 特殊字符。

[发布说明与测试范围](docs/release-4.0.0.md)列出已验证内容。旧论文专题脚本、旧版 HTML、整批 Snakemake 入口和原来的 Stage13 出版功能保留用于历史复现，含特定项目假设。通用版只用本文的分步入口。历史版本见 [v3.5.0](https://github.com/zhongpengliu/gwas-946-40/tree/v3.5.0)。
