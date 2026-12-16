# 水稻 GWAS v3.4.0 使用和验收说明

基线为 `fe2b7c6`。本次发布覆盖 Snakemake 主流程、Stage 13 标准入口、配置及测试。可重复性验证使用合成数据。崖州湾生产环境、原始材料、外部数据库及实际 SuSiE-inf 求解结果需另行验收。

## 查看关键变化

| 位置 | 规则 | 如何核对 |
|---|---|---|
| Stage 07 | MAGMA 样本量取性状文件实际非缺失人数。IID 集不一致、重复或有效人数小于 15 时停止 | 查看各性状日志。MAGMA 仍使用全质控群体 LD 参考 |
| Stage 08 | 保留原物理区间和代表 SNP。Tier 1 只统计同一 SNP 或直接连接到代表 SNP 且 r² 达标的各模型主峰 | 比较 `Regional_Tier` 和 `Evidence_Tier`，查看 `Model_Lead_SNPs`、`Model_Lead_r2`、`N_Linked_Camp*` |
| Stage 09 | 高缺失主峰按完整病例重拟合 GEMMA，沿用 PC 和亲缘矩阵，将基线与复核效应对齐至原始 ALT | 查看 `audit/complete_case_sensitivity.tsv` 的状态、样本量、方向、标准误和 P 值。查询异常会中止，无法估计的结果为 NA |
| Stage 09–11 | SuSiE 校验样本、坐标及双等位基因，按剂量等位基因统一 BETA 和 Z，只将明确收敛的结果写入正式汇总。基因打分按 QTL 隔离 | 查 `susie_summary.json` 的状态、排除原因和样本哈希，未收敛结果仅作窗口级审计。变更脚本会使旧缓存失效 |
| Stage 10 | RicePilaf 校验区间、参数、安装路径和脚本指纹。Stage 11 只读取本次生成的 Top 表 | 更新外部数据库或安装目录内的代码时使用新标签。综合分数仍为启发式排序 |
| Stage 11 | 按 IID 对齐 PC。使用方差分量网格与白化后的近似 F 检验。共同检验要求所有单倍型对比可估计 | `Hap_Test_Status` 为 OK 方可解释，另查 `Effective_Hap_DF`、`Design_Condition_Number` 及 `Untyped_Test_Status`。无样本标签的 K 必须保持 Stage 03 FAM 顺序 |
| Stage 12–13 | A 级要求未匹配参考库、可估计、跨性状 BH 校正值 < 0.05、至少两个证据维度及 HIGH/MODERATE 变异 | 全局 BH 包含每个性状 Stage 11 的有效候选与锚点检验。名义 P 或注释支持仍可进入探索性 B 级。保留旧文件名和分类 ID 供下游读取 |
| Stage 13 | 统一至 BIM 第一等位基因。所有计划的共享区间与性状组合计入 Bonferroni 分母。至少两个家族且所有标签都获得支持时描述符号，否则标为 Unresolved | `N_Valid_Traits`、`N_Supported_Traits`、`N_Trait_Families`、`Full_Effect_Details` 及 `Phenotype_40Traits_Pearson_N.tsv` |
| Stage 14 | 固定区间和代表 SNP，重算 Tier 1 的支持条件。保留更严格 LD 阈值、去除 QC 异常或缺少 QC 的单点模型及逐模型剔除的结果 | `output/ALL40_Tier_Robustness.<tag>.tsv`。查看 `Tier_Changed`、`Tier1_Retained_*` 和 `Tier1_Lost_If_Omitted`。非 Tier 1 的保留状态为 NA |

## 默认选择及科学边界

- `consensus.tier1_min_lead_r2` 默认 0.6，Stage 14 用 max(0.8, 配置值) 做敏感性检查。r² 来自 Stage 01 全质控群体。缺失 LD 不计跨模型支持，缺少其他染色体的锚点另记 LD_NOT_TESTED。区域规则可保留 Tier 2。区域内可能仍有多个独立信号。Regional_Tier 是同一轮 QC 下按区域统计的对照，历史运行数值须另存后比较。
- 仅用 `study_wide_primary_model: gemma_lmm` 对照单性状 Bonferroni 阈值除以 40。没有该模型的候选记录时标 NA。该参考值不控制整套模型搜索和选点过程的错误率。更改研究性状时同步检查 `study_wide_n_traits`。
- `config/trait_families.tsv` 合并三个抽穗期标签和四个白叶枯病小种标签。未列出的标签按名称分别计数。家族数不代表独立重复。锚点符号仅作筛选后描述，共享区域不证明多效性或育种权衡。
- 全局校正仅覆盖已筛选检验。高优先级、参考库未匹配、PIP 和统计共定位各有不同含义，均需独立验证。SuSiE 使用表型非缺失样本标准化剂量的 Gram 矩阵，尚未进行混合模型残差化。五折验证只衡量在全样本选定位点后的方向和斜率稳定性。
- 本次未开展结构化零假设模拟、跨环境或外部群体验证、完整嵌套重选点预测验证。随附的历史 HTML 文档、专用审计包及 `s13_xoo_*` 等独立脚本可能保留旧数据或手工标签。本版发布报告请使用 `slurm/submit_stage13.sbatch` 调用的主流程。

## 本地离线复核

在项目根目录，使用带有 NumPy、SciPy、PyYAML、pandas、Matplotlib、openpyxl 的 Python 3.10+ 环境。完整测试还使用 Snakemake 8.18.2、PLINK 1.9、GEMMA 0.98.5、R 和 data.table、ggplot2、gridExtra。某些外部工具缺失时相应测试会跳过，请检查 skipped 计数。

```bash
OPENBLAS_NUM_THREADS=1 python -m unittest discover -s tests -v
```

测试包括完全与部分共线、真正的非零效应、390 kb 间隔的 LD 正反例、弱证据与等位基因反向、无效缓存、未收敛窗口、重叠 QTL、缺失 PIP 作图、跨阶段表格及双模式 40 性状 DAG。SuSiE 测试使用模拟求解器。DAG 测试使用临时占位输入，不会提交任务。

## 崖州湾首次运行与回退

先保留旧代码、配置、历史输出及正在运行的工作目录。默认路径沿用崖州湾原项目。独立安装时同步调整 config、Slurm 脚本和项目资源路径。新标签只隔离 Stage 08 起的分性状结果与汇总，Stage 01–07、部分参考库和临时资源仍共享。Stage 07 校验变化可能触发 MAGMA 重跑。需要完全隔离时使用独立项目和输出目录并保留必要的上游输入。

以下示例在配置好的项目根目录运行，先做环境检查与干跑。

```bash
bash env/check_env.sh config/config.yaml
snakemake all --dry-run --cores 2 --config use_bpea=false downstream_tag=v340_no_bpea
snakemake all --dry-run --cores 2 --config use_bpea=true downstream_tag=v340_with_bpea
```

确认依赖清单、可用空间及共享输出后，选择一种模式执行。以下示例只提交无 BPEA 模式。Stage 14 为直接依赖 Stage 12 汇总的独立审计，已包含在 all 中。Stage 13 在 all 成功后读取对应审计表。

```bash
mkdir -p log
job=$(sbatch --parsable slurm/submit_pipeline.sbatch all "--config use_bpea=false downstream_tag=v340_no_bpea")
sbatch --dependency="afterok:${job%%;*}" slurm/submit_stage13.sbatch v340_no_bpea
```

切换到有 BPEA 模式时，将两处标签改为 `v340_with_bpea` 并设置 `use_bpea=true`。不要混用新旧版中间表。更改配置后从干跑开始复核。

验收需核对 40 个性状是否齐全、Stage 14 与 Master 的性状和 QTL 键是否一致、LD 缺失及变级原因，以及完整病例、条件 LMM、单倍型和 SuSiE 的各类非 OK 状态。再抽查原始 GWAS 与效应等位基因。出现异常时停止使用新标签的报告。切回保留的基线代码、配置和旧输出，若已覆盖共享文件则从备份恢复。无需删除任何新结果。
