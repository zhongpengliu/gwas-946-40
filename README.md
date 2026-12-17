# 水稻定量性状 GWAS · v4.1.0

同一面板换性状时，只需要换批次名和表型表。每个批次写入 `runs/批次名/`，每次手动提交一个阶段。复用面板的常规顺序是 **00 → 02 → 04 至 14**，跳过 01 和 03。新建面板时按 00 至 14 顺序执行。

## 1. 准备数据

在装有项目依赖的崖州湾账号下运行。需要 Python 3.10+、NumPy、PyYAML、Snakemake 8、cluster-generic 插件和[站点配置](config/config.yaml)中的容器、软件及 MSU7 参考数据。克隆只下载代码。

```bash
git clone --branch v4.1.0 https://github.com/zhongpengliu/gwas-946-40.git rice-gwas-v4.1.0
cd rice-gwas-v4.1.0
```

[示例表型表](examples/traits.tsv)使用虚构样本。实际输入保存为 UTF-8 制表符分隔的 TSV，首行是列名，第一列是材料 ID。每份材料一行，其余各列是已经整理的定量性状。

- 使用面板全部 ID，按文本保留前导零。顺序可以不同。未测的性状填 `NA`。缺少面板材料、重复 ID、重复列名、非数值或无变化的性状会停止。多出的行不计入面板有效人数。
- 推荐性状名以字母开头，使用英文字母、数字和下划线。不要使用 `Taxa` 或与首列相同的名字。若有地点、组别等信息，建批次时用 `--traits Height GrainWeight` 明确选择性状。
- 每个入选性状在面板内至少有 15 个非缺失观测和两个不同数值。15 是 MAGMA 和 SuSiE 的程序下限。请结合变异频率、群体结构和缺失情况另行评估统计功效。

## 2. 建立一个新批次

```bash
# 同一面板换表型。下次换掉 height_01 和数据文件路径即可。
~/miniconda3/bin/python3 gwas.py init height_01 ~/data/height.tsv --panel ~/population_snp/rice_gwas_panel_v410
```

检查终端列出的性状、模型和校正分母。程序把选中的列写入 `runs/height_01/input/traits.tsv`，把本批参数写入 `runs/height_01/config/config.yaml`。建批后不要改这两个文件。已有批次、已有阶段结果或未释放的锁会阻止重复执行。

| 需求 | 初始化时使用的参数 |
|---|---|
| 只分析指定列 | `--traits Height GrainWeight` |
| 跨批次计划分析 40 个性状 | 每批均加 `--study-size 40`。默认值是本批性状数，只影响 Stage08 研究范围校正 |
| 提供外部 H² | `--heritability h2.csv`。按 [output_col,H2](examples/h2.csv) 匹配，H² 在 0 到 1 之间或为 NA。可选 source_type 填 BLUP、zBLUP、SingleEnv 或 External |
| 开关 BPEA | `--bpea` 或 `--no-bpea`，省略时采用站点的 models.bpea |
| 使用站点配置副本 | `--site config/site.local.yaml`。可在其中指定固定 panel_dir，以后省略 `--panel` |
| 从原始 VCF 新建面板 | 省略 `--panel` 且站点不配置 panel_dir，检查 vcf 和 keep_samples_list。Stage01 按所选性状的观测情况保留材料 |

复用面板时会核对 FAM、VCF 样本、亲缘矩阵顺序表、PC、工具协变量、亚群和矩阵维度。输入包括面板内的 `final_clean.vcf.gz` 与 `keep.vcf.gz` 及索引，后者用于深度检查。无需建面板前的原始 VCF 和原始样本清单。请保留面板及其软链接指向的文件。**没有 kinship.ids.tsv 的旧面板**需要从同一批基因型重建带顺序记录的亲缘矩阵。勿自行按当前 FAM 给未知顺序的旧矩阵补标签。崖州湾上方路径已完成此核对。

## 3. 单独提交每个阶段

从仓库根目录运行。以下每个命令对应一个独立操作。等前一个主控作业在 Slurm 显示 `COMPLETED` 且退出码为 `0:0`，再执行下一条。

```bash
# 环境和调度实测。查看 slurm-作业号.out 末尾的 PASS 或 FAIL。
sbatch slurm/stage.sbatch height_01 00
```

```bash
# 复用面板，检查对齐后的样本数、缺失和 H²。
sbatch slurm/stage.sbatch height_01 02
```

```bash
# 只预览 Stage04，不提交计算。没有上游文件会报错。
~/miniconda3/bin/python3 gwas.py step height_01 04 --dry-run
```

```bash
# 正式运行 Stage04。以后逐步把末尾两位换成 05、06 等。
sbatch slurm/stage.sbatch height_01 04
```

查询使用 `sacct -X -j 作业号 -o JobID,State,ExitCode,Elapsed`。失败后先检查主控日志，再看本批 `log/stage编号/` 及 `log/slurm-*`。已有部分输出时另建批次。不要删除锁或覆盖目录。

主控默认 2 核、12 小时，使用站点默认分区。长作业可显式选择分区和时限，例如 `sbatch --partition=Low --time=4-00:00:00 slurm/stage.sbatch height_01 06`。主控和子作业都省略 Slurm 内存参数。调整子作业线程上限、分区和账号见[调度说明](profiles/cluster_generic/README.md)。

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
| 09 | 精细定位、可选条件模型与缺失敏感性 | 08 |
| 10 | SnpEff、RicePilaf | 08 |
| 11 | 候选、单倍型、同样本比较 | 07–10 |
| 12 | 按性状的报告、图和 `AllTraits_*.tsv` | 00–11 |
| 13 | `Stage13_Candidates/Candidates.tsv` | 08、11 |
| 14 | `AllTraits_Tier_Robustness.*.tsv` | 04、12 |

所有输出相对于 `runs/批次名/output/`。05–07 在 `traits/性状/` 下，08–12 再分为 `no_bpea` 或 `with_bpea`。阶段之间不会自动补跑。多个性状可在同一阶段调度并行作业。已有阶段目录包括失败后留下的部分结果均受保护，重新分析请另建批次。复用面板可省去重复的 01 和 03。

## 如何读候选结果

- Stage08 的 `Model_Lead_r2` 仍来自全质控面板。新增 `Model_Lead_r2_Pheno` 和 `Model_Lead_N_Pheno` 分别给出该性状有测值且两个位点均有分型时的剂量相关平方和人数。`Lead_LD_Sensitivity` 的 CROSSED 表示跨过分级阈值，NA 表示无法比较，二者都需要复核。
- Stage05 的 `blink_audit.json` 记录 Kansas 来源。没有显著位点时仍保存全基因组扫描表。BLUPmrMLM 的标准化文件保留流程需要的坐标、效应与 LOD，原始表结构和[较早版本不同](docs/release-4.1.0.md)。
- Stage11 的 `MONOMORPHIC_OTHER` 表示共同样本中对照只剩一组。相应条件检验 P 为 NA，只能解读不含该对照的基线。
- Stage13 的 `N_High_Mod` 为功能变异数，`N_Func_P` 为有有效 P 值的变异数。`Func_Var_Status` 区分 NO_VARIANTS、NO_VALID_P、PARTIAL 和 OK。只有确实观察到的 P 值才参与取最小值。
- `Top_Candidate_Genes_Per_QTL.tsv` 按既有多维证据排序。默认每个入选 QTL 最多取 3 个非 TE 基因。`Top_Gene_Haplotype_Contrasts.tsv` 检验每个入选基因，性状内 BH 仅使用可检验的 P 值。失败原因保留在状态列。
- `Candidate_Pairs.tsv` 比较同一区间内的候选。共同样本必须通过两边的分组要求，少于阈值的组反复剔除直至稳定。`shared` 和 `given_other` 分别对应同样本基线和控制另一基因。完整检验遇到共线性保留 `PARTIAL_ALIAS`。`extra_given_other` 只检验剩余可估计维度。检查样本数和自由度后再解释。
- `given_peak` 使用 Stage08 的 **Rep_SNP**，它可能不同于单个模型的主峰或最高 PIP 位点。对照列为 `shared_peak_called`，仅纳入主峰有分型的共同样本。重复坐标、单态及缺失标记明确标记。条件分析为探索性检验，未纳入候选主检验 BH。
- Stage13 的 `BH_Planned` 以本批全部入选的性状、区间及基因组合为分母，不可估计项保留 NA，不计额外锚点。`Coverage` 为可用分组人数占该性状有效样本的比例。候选从同一批 GWAS 中筛出，排名、单倍型关联和变异 PIP 不能证明因果。

## 适用范围

完整候选评分需要 GEMMA、rMVP MLM、MAGMA、SuSiE、SnpEff 和 RicePilaf。关闭这些必需模块会在初始化时报错，避免不同批次的四维评分含义改变。EMMAX 两种模式需要成对开关。LD 图和条件分析可分别关闭，关闭后不调度相应作业。SuSiE 来源可指定已启用的单点模型，条件模型基线固定来自 GEMMA。

当前支持同一水稻参考体系下的定量性状宽表，包括外部已估计的 BLUP。重复测量长表需要预先整理。二分类专用模型、自动拟合 BLUP、自动 QEI 和跨物种分析不在本入口内。迁移到其他站点时用 `--site` 指定配置副本，并核对 Slurm 分区、账号、软件路径和参考数据。仓库和计算目录路径请避免空格与 shell 特殊字符。

[发布说明与测试范围](docs/release-4.1.0.md)列出已验证内容。旧论文专题脚本、旧版 HTML、整批 Snakemake 入口和原来的 Stage13 出版功能保留用于历史复现，含特定项目假设。通用版只用本文的分步入口。上一版见 [v4.0.0](https://github.com/zhongpengliu/gwas-946-40/tree/v4.0.0)。
